package biokt.structure

import kotlin.math.cos
import kotlin.math.exp
import kotlin.math.sin
import kotlin.math.sqrt

/** ESM-2 (facebook/esm2_t6_8M_UR50D) per-residue embeddings, 320 dimensions per residue.
 *
 * A plain Kotlin port of the Hugging Face EsmModel forward pass in eval mode: pre-norm transformer
 * layers with rotary position embeddings, GELU (erf form, as in the ESM code), and a final LayerNorm.
 * Weights come from structure/weights/esm2_t6_8m.bin. Output rows match
 * benchmarks/vaccine/scripts/compute_esm_residue_embeddings.py (special tokens removed).
 *
 * Letters are upper-cased. Letters outside the ESM vocabulary map to <unk>, as the Hugging Face tokenizer does.
 */
class Esm2Encoder(weights: TensorArchive) {
    private val wordEmbeddings = weights["embeddings.word_embeddings.weight"].data
    private val invFreq = weights["rotary_embeddings.inv_freq"].data
    private val layers = (0 until LAYERS).map { EncoderLayer(weights, "encoder.layer.$it.") }
    private val finalNorm = LayerNorm(weights, "encoder.emb_layer_norm_after.")

    init {
        require(invFreq.size == HEAD_DIM / 2) { "Unexpected rotary frequency count ${invFreq.size}" }
    }

    /** Residue embeddings for [sequence], one row of [HIDDEN] floats per residue. */
    fun embed(sequence: String): Array<FloatArray> {
        val residues = sequence.uppercase()
        require(residues.isNotEmpty()) { "Empty sequence" }
        require(residues.length <= MAX_RESIDUES) { "ESM-2 accepts at most $MAX_RESIDUES residues, got ${residues.length}" }
        require(residues.all { it in 'A'..'Z' }) { "Sequence contains non-letter characters" }

        val tokens = IntArray(residues.length + 2)
        tokens[0] = CLS_ID
        tokens[tokens.size - 1] = EOS_ID
        for (i in residues.indices) tokens[i + 1] = tokenId(residues[i])

        // Rotary tables: position p times the frequency for dimension d (the frequency pattern repeats in both halves).
        val cosTable = Array(tokens.size) { p -> DoubleArray(HEAD_DIM) { d -> cos(p * invFreq[d % (HEAD_DIM / 2)].toDouble()) }.toFloats() }
        val sinTable = Array(tokens.size) { p -> DoubleArray(HEAD_DIM) { d -> sin(p * invFreq[d % (HEAD_DIM / 2)].toDouble()) }.toFloats() }

        // The Hugging Face embedding layer scales by (1 - 0.15*0.8) / (1 - observed mask ratio). No mask tokens
        // occur here, so the factor is 0.88.
        var x = Array(tokens.size) { t ->
            FloatArray(HIDDEN) { j -> wordEmbeddings[tokens[t] * HIDDEN + j] * TOKEN_DROPOUT_SCALE }
        }
        for (layer in layers) x = layer.forward(x, cosTable, sinTable)
        x = finalNorm.apply(x)
        return x.copyOfRange(1, x.size - 1)
    }

    private fun tokenId(letter: Char): Int = if (letter in VOCAB_LETTERS) VOCAB_LETTERS.indexOf(letter) + VOCAB_OFFSET else UNK_ID

    private inner class EncoderLayer(w: TensorArchive, prefix: String) {
        private val attentionNorm = LayerNorm(w, prefix + "attention.LayerNorm.")
        private val query = Linear(w, prefix + "attention.self.query.")
        private val key = Linear(w, prefix + "attention.self.key.")
        private val value = Linear(w, prefix + "attention.self.value.")
        private val attentionOut = Linear(w, prefix + "attention.output.dense.")
        private val ffnNorm = LayerNorm(w, prefix + "LayerNorm.")
        private val ffnIn = Linear(w, prefix + "intermediate.dense.")
        private val ffnOut = Linear(w, prefix + "output.dense.")

        fun forward(input: Array<FloatArray>, cos: Array<FloatArray>, sin: Array<FloatArray>): Array<FloatArray> {
            val normed = attentionNorm.apply(input)
            val q = query.apply(normed)
            val k = key.apply(normed)
            val v = value.apply(normed)
            // ESM scales the query by 1/sqrt(head_dim) before the rotary embedding, and the logits are not scaled again.
            val scale = 1f / sqrt(HEAD_DIM.toFloat())
            for (row in q) for (j in row.indices) row[j] *= scale
            applyRotary(q, cos, sin)
            applyRotary(k, cos, sin)
            val attended = attention(q, k, v)
            val afterAttention = addInto(input, attentionOut.apply(attended))
            val inter = ffnIn.apply(ffnNorm.apply(afterAttention))
            for (row in inter) for (j in row.indices) row[j] = gelu(row[j])
            return addInto(afterAttention, ffnOut.apply(inter))
        }
    }

    companion object {
        const val HIDDEN = 320
        const val HEADS = 20
        const val HEAD_DIM = HIDDEN / HEADS
        const val LAYERS = 6
        const val MAX_RESIDUES = 1022
        const val WEIGHTS_RESOURCE = "/structure/weights/esm2_t6_8m.bin"

        private const val CLS_ID = 0
        private const val EOS_ID = 2
        private const val UNK_ID = 3
        private const val VOCAB_OFFSET = 4
        private const val TOKEN_DROPOUT_SCALE = 0.88f
        /** Token ids 4..32 in facebook/esm2_t6_8M_UR50D: L A G V S E R T I D P K Q N F Y M H W C X B U Z O . - <null_1> <mask>. */
        private const val VOCAB_LETTERS = "LAGVSERTIDPKQNFYMHWCXBUZO"

        fun load(): Esm2Encoder = Esm2Encoder(TensorArchive.resource(WEIGHTS_RESOURCE))
    }
}

private class Linear(w: TensorArchive, prefix: String) {
    private val weight = w[prefix + "weight"].also { require(it.shape.size == 2) }
    private val bias = w[prefix + "bias"].data
    private val outDim = weight.shape[0]
    private val inDim = weight.shape[1]

    fun apply(rows: Array<FloatArray>): Array<FloatArray> {
        val wd = weight.data
        return Array(rows.size) { t ->
            val x = rows[t]
            FloatArray(outDim) { o ->
                var s = bias[o].toDouble()
                val base = o * inDim
                for (i in 0 until inDim) s += wd[base + i].toDouble() * x[i]
                s.toFloat()
            }
        }
    }
}

private class LayerNorm(w: TensorArchive, prefix: String) {
    private val gamma = w[prefix + "weight"].data
    private val beta = w[prefix + "bias"].data

    fun apply(rows: Array<FloatArray>): Array<FloatArray> = Array(rows.size) { t ->
        val x = rows[t]
        val n = x.size
        var mean = 0.0
        for (v in x) mean += v
        mean /= n
        var variance = 0.0
        for (v in x) variance += (v - mean) * (v - mean)
        variance /= n
        val inv = 1.0 / sqrt(variance + EPS)
        FloatArray(n) { j -> ((x[j] - mean) * inv * gamma[j] + beta[j]).toFloat() }
    }

    private companion object {
        const val EPS = 1e-5
    }
}

/** Rotates each head's query or key in place. Pairs dimension d with d + half, as rotate_half does. */
private fun applyRotary(rows: Array<FloatArray>, cos: Array<FloatArray>, sin: Array<FloatArray>) {
    val half = Esm2Encoder.HEAD_DIM / 2
    val original = FloatArray(Esm2Encoder.HEAD_DIM)
    for (t in rows.indices) {
        val row = rows[t]
        for (h in 0 until Esm2Encoder.HEADS) {
            val base = h * Esm2Encoder.HEAD_DIM
            for (d in 0 until Esm2Encoder.HEAD_DIM) original[d] = row[base + d]
            for (d in 0 until Esm2Encoder.HEAD_DIM) {
                val rotated = if (d < half) -original[d + half] else original[d - half]
                row[base + d] = original[d] * cos[t][d] + rotated * sin[t][d]
            }
        }
    }
}

/** Multi-head self-attention over the whole sequence (no mask: a single unpadded protein). */
private fun attention(q: Array<FloatArray>, k: Array<FloatArray>, v: Array<FloatArray>): Array<FloatArray> {
    val n = q.size
    val dim = Esm2Encoder.HEAD_DIM
    val out = Array(n) { FloatArray(Esm2Encoder.HIDDEN) }
    val scores = DoubleArray(n)
    for (h in 0 until Esm2Encoder.HEADS) {
        val base = h * dim
        for (p in 0 until n) {
            var max = Double.NEGATIVE_INFINITY
            for (s in 0 until n) {
                var dot = 0.0
                for (d in 0 until dim) dot += q[p][base + d].toDouble() * k[s][base + d]
                scores[s] = dot
                if (dot > max) max = dot
            }
            var total = 0.0
            for (s in 0 until n) {
                scores[s] = exp(scores[s] - max)
                total += scores[s]
            }
            for (s in 0 until n) {
                val weight = scores[s] / total
                for (d in 0 until dim) out[p][base + d] += (weight * v[s][base + d]).toFloat()
            }
        }
    }
    return out
}

private fun addInto(a: Array<FloatArray>, b: Array<FloatArray>): Array<FloatArray> =
    Array(a.size) { t -> FloatArray(a[t].size) { j -> a[t][j] + b[t][j] } }

private fun DoubleArray.toFloats(): FloatArray = FloatArray(size) { this[it].toFloat() }

/** Exact GELU with the erf form used by the ESM code: x * 0.5 * (1 + erf(x / sqrt(2))). */
internal fun gelu(x: Float): Float = (x * 0.5 * (1.0 + erf(x / sqrt(2.0)))).toFloat()

/** erf with absolute error below 1.5e-7 (Abramowitz and Stegun 7.1.26). */
internal fun erf(x: Double): Double {
    val sign = if (x < 0) -1.0 else 1.0
    val ax = kotlin.math.abs(x)
    val t = 1.0 / (1.0 + 0.3275911 * ax)
    val poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))))
    return sign * (1.0 - poly * exp(-ax * ax))
}

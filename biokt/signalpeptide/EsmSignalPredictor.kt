package biokt.signalpeptide

import biokt.structure.Esm2Encoder
import kotlin.math.exp
import kotlin.random.Random

/**
 * Learned signal peptide detector: ESM-2 8M residue embeddings (BioKt's Kotlin encoder, no Python) pooled over the
 * N-terminal 70 residues, then L2-regularised logistic regression trained by gradient descent.
 *
 * Features (640): mean embedding over residues 1-35, and mean embedding over residues 36-70.
 * The encoder sees only the first 70 residues in both training and scoring, so the two are consistent.
 * Detection only; cleavage position is not predicted here.
 */
class EsmSignalPredictor private constructor(
    private val encoder: Esm2Encoder,
    private val mean: DoubleArray,
    private val sd: DoubleArray,
    private val weights: DoubleArray,
    private val bias: Double
) {
    /** Probability that the protein has a signal peptide. */
    fun probability(sequence: String): Double = probabilityOfFeatures(features(encoder, sequence))

    /** Probability from a precomputed [features] vector (same layout as [features]). */
    fun probabilityOfFeatures(f: DoubleArray): Double {
        var z = bias
        for (j in f.indices) z += weights[j] * ((f[j] - mean[j]) / sd[j])
        return sigmoid(z)
    }

    companion object {
        const val WINDOW = 70
        const val HALF = 35
        const val FEATURES = 640
        const val EPOCHS = 400
        const val LEARNING_RATE = 0.05
        const val L2 = 1e-3

        fun features(encoder: Esm2Encoder, sequence: String): DoubleArray {
            val seq = sequence.uppercase().take(WINDOW)
            val emb = encoder.embed(seq)
            val out = DoubleArray(FEATURES)
            val n = emb.size
            for (pos in 0 until n) {
                val base = if (pos < HALF) 0 else 320
                for (d in 0 until 320) out[base + d] += emb[pos][d].toDouble()
            }
            val firstCount = minOf(n, HALF).coerceAtLeast(1).toDouble()
            val secondCount = (n - HALF).coerceAtLeast(1).toDouble()
            for (d in 0 until 320) {
                out[d] = out[d] / firstCount
                out[320 + d] = out[320 + d] / secondCount
            }
            return out
        }

        fun train(encoder: Esm2Encoder, data: List<Pair<String, Int>>): EsmSignalPredictor =
            fit(encoder, data.map { features(encoder, it.first) }, data.map { it.second })

        /** Fits on precomputed [features] vectors, so cross-validation does not re-run the encoder. */
        fun fit(encoder: Esm2Encoder, raw: List<DoubleArray>, labels: List<Int>): EsmSignalPredictor {
            val d = FEATURES
            val mean = DoubleArray(d) { j -> raw.sumOf { it[j] } / raw.size }
            val sd = DoubleArray(d) { j ->
                val v = Math.sqrt(raw.sumOf { (it[j] - mean[j]) * (it[j] - mean[j]) } / raw.size)
                if (v < 1e-9) 1.0 else v
            }
            val x = raw.map { f -> DoubleArray(d) { (f[it] - mean[it]) / sd[it] } }
            val y = labels.map { it.toDouble() }
            val w = DoubleArray(d)
            var b = 0.0
            val n = x.size
            for (epoch in 0 until EPOCHS) {
                val gw = DoubleArray(d)
                var gb = 0.0
                for (i in 0 until n) {
                    var z = b
                    val xi = x[i]
                    for (j in 0 until d) z += w[j] * xi[j]
                    val err = sigmoid(z) - y[i]
                    for (j in 0 until d) gw[j] += err * xi[j]
                    gb += err
                }
                for (j in 0 until d) w[j] -= LEARNING_RATE * (gw[j] / n + L2 * w[j])
                b -= LEARNING_RATE * gb / n
            }
            return EsmSignalPredictor(encoder, mean, sd, w, b)
        }

        private fun sigmoid(z: Double): Double = 1.0 / (1.0 + exp(-z))

        /** Stratified random split indices used by cross-validation. */
        fun folds(labels: List<Int>, k: Int, seed: Long): IntArray {
            val rng = Random(seed)
            val assign = IntArray(labels.size)
            for (label in listOf(0, 1)) {
                val idx = labels.indices.filter { labels[it] == label }.shuffled(rng)
                idx.forEachIndexed { j, i -> assign[i] = j % k }
            }
            return assign
        }
    }
}

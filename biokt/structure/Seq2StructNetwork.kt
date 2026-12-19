package biokt.structure

import kotlin.math.exp
import kotlin.math.max
import kotlin.math.tanh

/** Per-residue output of [Seq2StructNetwork].
 *
 * [probabilities] rows are [coil, helix, strand], in the training label order (prepare_structure_dataset.py).
 * This is NOT the order of [SecondaryStructurePredictor], which uses C, E, H.
 * [contactNumber] is the predicted number of CA atoms within 10 angstroms of each residue.
 */
class Seq2StructOutput(val probabilities: Array<FloatArray>, val contactNumber: FloatArray) {
    /** Most likely class per residue as a string of C (coil), H (helix) and E (strand). */
    fun secondaryStructure(): String = probabilities.joinToString("") { p ->
        when (p.indices.maxBy { p[it] }) {
            0 -> "C"
            1 -> "H"
            else -> "E"
        }
    }
}

/** The selected sequence-to-structure head (esm_cnn_bilstm, benchmarks/vaccine/scripts/train_sequence_to_structure_esm.py).
 *
 * Input is the ESM-2 residue embedding from [Esm2Encoder]. Forward pass: 1x1 projection to 128 channels with ReLU,
 * four residual dilated-convolution blocks (dilations 1, 2, 4, 8), one bidirectional LSTM layer (128 per direction),
 * then linear heads for secondary structure and contact number. Dropout is off at inference.
 * Weights come from structure/weights/seq2struct_esm_cnn_bilstm.bin.
 */
class Seq2StructNetwork(weights: TensorArchive) {
    private val proj = Conv1x1(weights["proj.weight"], weights["proj.bias"])
    private val blocks = DILATIONS.map { dil ->
        ResBlock(
            c1 = Conv5(weights, "convs.${DILATIONS.indexOf(dil)}.c1.", dilation = dil),
            c2 = Conv5(weights, "convs.${DILATIONS.indexOf(dil)}.c2.", dilation = 1)
        )
    }
    private val lstm = BiLstm(weights, "lstm.")
    private val ssWeight = weights["ss_head.weight"].data
    private val ssBias = weights["ss_head.bias"].data
    private val cnWeight = weights["cn_head.weight"].data
    private val cnBias = weights["cn_head.bias"].data.let { it[0] }

    init {
        require(weights["proj.weight"].shape.contentEquals(intArrayOf(CHANNELS, Esm2Encoder.HIDDEN, 1)))
    }

    /** Predicts from per-residue embeddings (one row of [Esm2Encoder.HIDDEN] values per residue). */
    fun predict(embedding: Array<FloatArray>): Seq2StructOutput {
        require(embedding.isNotEmpty()) { "Empty embedding" }
        require(embedding.all { it.size == Esm2Encoder.HIDDEN }) { "Each residue needs ${Esm2Encoder.HIDDEN} features" }
        var h = proj.apply(embedding)
        for (block in blocks) h = block.apply(h)
        val features = lstm.apply(h)

        val probabilities = Array(features.size) { t ->
            val logits = DoubleArray(3) { c ->
                var s = ssBias[c].toDouble()
                for (j in 0 until FEATURES) s += ssWeight[c * FEATURES + j].toDouble() * features[t][j]
                s
            }
            softmax(logits)
        }
        val contact = FloatArray(features.size) { t ->
            var s = cnBias.toDouble()
            for (j in 0 until FEATURES) s += cnWeight[j].toDouble() * features[t][j]
            // The training target is the CA count divided by 30; return the count.
            (s * CONTACT_SCALE).toFloat()
        }
        return Seq2StructOutput(probabilities, contact)
    }

    /** Predicts from the ESM-2 embedding of [sequence]. */
    fun predict(sequence: String, encoder: Esm2Encoder): Seq2StructOutput = predict(encoder.embed(sequence))

    companion object {
        const val WEIGHTS_RESOURCE = "/structure/weights/seq2struct_esm_cnn_bilstm.bin"
        private const val CHANNELS = 128
        private const val FEATURES = 256  // bidirectional LSTM output: 128 forward + 128 backward
        private const val CONTACT_SCALE = 30.0
        private val DILATIONS = listOf(1, 2, 4, 8)

        fun load(): Seq2StructNetwork = Seq2StructNetwork(TensorArchive.resource(WEIGHTS_RESOURCE))

        private fun softmax(logits: DoubleArray): FloatArray {
            val top = logits.max()
            val e = DoubleArray(logits.size) { exp(logits[it] - top) }
            val total = e.sum()
            return FloatArray(logits.size) { (e[it] / total).toFloat() }
        }
    }
}

/** Kernel-size-1 convolution: a linear map on each residue. Weight shape (out, in, 1). */
private class Conv1x1(weight: Tensor, bias: Tensor) {
    private val outDim = weight.shape[0]
    private val inDim = weight.shape[1]
    private val w = weight.data
    private val b = bias.data

    fun apply(x: Array<FloatArray>): Array<FloatArray> = Array(x.size) { t ->
        FloatArray(outDim) { o ->
            var s = b[o].toDouble()
            for (i in 0 until inDim) s += w[o * inDim + i].toDouble() * x[t][i]
            max(0.0, s).toFloat()
        }
    }
}

/** Kernel-size-5 convolution with zero padding that keeps the length. Weight shape (out, in, 5). */
private class Conv5(weights: TensorArchive, prefix: String, private val dilation: Int) {
    private val weight = weights[prefix + "weight"]
    private val w = weight.data
    private val b = weights[prefix + "bias"].data
    private val outDim = weight.shape[0]
    private val inDim = weight.shape[1]

    /** Output at position p reads inputs at p + (k - 2) * dilation, matching PyTorch padding = 2 * dilation. */
    fun apply(x: Array<FloatArray>): Array<FloatArray> = Array(x.size) { p ->
        FloatArray(outDim) { o ->
            var s = b[o].toDouble()
            for (k in 0 until KERNEL) {
                val q = p + (k - KERNEL / 2) * dilation
                if (q < 0 || q >= x.size) continue
                for (i in 0 until inDim) s += w[(o * inDim + i) * KERNEL + k].toDouble() * x[q][i]
            }
            s.toFloat()
        }
    }

    private companion object {
        const val KERNEL = 5
    }
}

/** Residual block: out = ReLU(x + conv2(ReLU(conv1(x)))), as in train_sequence_to_structure_esm.py. */
private class ResBlock(private val c1: Conv5, private val c2: Conv5) {
    fun apply(x: Array<FloatArray>): Array<FloatArray> {
        val inner = c1.apply(x)
        for (row in inner) for (j in row.indices) row[j] = max(0f, row[j])
        val conv = c2.apply(inner)
        return Array(x.size) { t -> FloatArray(x[t].size) { j -> max(0f, x[t][j] + conv[t][j]) } }
    }
}

/** One-layer bidirectional LSTM. Gate order in the weights is input, forget, cell, output (PyTorch convention). */
private class BiLstm(weights: TensorArchive, prefix: String) {
    private val hidden = weights[prefix + "weight_hh_l0"].shape[1]
    private val fwd = Direction(weights, prefix, "")
    private val bwd = Direction(weights, prefix, "_reverse")

    fun apply(x: Array<FloatArray>): Array<FloatArray> {
        val f = fwd.run(x, reverse = false)
        val b = bwd.run(x, reverse = true)
        return Array(x.size) { t -> FloatArray(2 * hidden) { j -> if (j < hidden) f[t][j] else b[t][j - hidden] } }
    }

    private inner class Direction(weights: TensorArchive, prefix: String, suffix: String) {
        private val wIh = weights[prefix + "weight_ih_l0$suffix"].data
        private val wHh = weights[prefix + "weight_hh_l0$suffix"].data
        private val bIh = weights[prefix + "bias_ih_l0$suffix"].data
        private val bHh = weights[prefix + "bias_hh_l0$suffix"].data
        private val inDim = weights[prefix + "weight_ih_l0$suffix"].shape[1]

        fun run(x: Array<FloatArray>, reverse: Boolean): Array<FloatArray> {
            val out = Array(x.size) { FloatArray(hidden) }
            val h = DoubleArray(hidden)
            val c = DoubleArray(hidden)
            val gates = DoubleArray(4 * hidden)
            val order = if (reverse) x.indices.reversed() else x.indices
            for (t in order) {
                for (g in 0 until 4 * hidden) {
                    var s = bIh[g].toDouble() + bHh[g].toDouble()
                    val rowIh = g * inDim
                    for (i in 0 until inDim) s += wIh[rowIh + i].toDouble() * x[t][i]
                    val rowHh = g * hidden
                    for (j in 0 until hidden) s += wHh[rowHh + j] * h[j]
                    gates[g] = s
                }
                for (j in 0 until hidden) {
                    val i = sigmoid(gates[j])
                    val f = sigmoid(gates[hidden + j])
                    val gg = tanh(gates[2 * hidden + j])
                    val o = sigmoid(gates[3 * hidden + j])
                    c[j] = f * c[j] + i * gg
                    h[j] = o * tanh(c[j])
                    out[t][j] = h[j].toFloat()
                }
            }
            return out
        }
    }

    private fun sigmoid(v: Double): Double = 1.0 / (1.0 + exp(-v))
}

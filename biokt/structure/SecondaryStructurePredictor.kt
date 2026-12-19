package biokt.structure

import kotlin.math.exp
import kotlin.math.max

/** Three-state secondary-structure predictor (C coil, E strand, H helix), per residue.
 *
 * A one-hidden-layer network (64 ReLU units, softmax output) over a window of 15 residues (+/-7),
 * trained by benchmarks/vaccine/scripts/train_ss.py on AlphaFold models. Its labels come from phi/psi
 * regions, NOT from DSSP, so its accuracy is measured against those labels. It is not PSIPRED and
 * should not be compared with PSIPRED's published accuracy.
 *
 * Weights: structure/ss-weights.txt. Inputs are one-hot residues: 20 standard amino acids, X, and pad.
 */
object SecondaryStructurePredictor {
    const val WINDOW = 7
    private const val SYMBOLS = 22
    private const val X_INDEX = 20
    private const val PAD_INDEX = 21
    private const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
    private const val RESOURCE = "/structure/ss-weights.txt"
    /** Output order matches the scikit-learn class order used in training. */
    const val STATES = "CEH"

    private class Network(val inputs: Int, val hidden: Int, val outputs: Int,
                          val w1: Array<DoubleArray>, val b1: DoubleArray,
                          val w2: Array<DoubleArray>, val b2: DoubleArray)

    private val network: Network by lazy { load() }

    /** Per-residue probabilities in [STATES] order (C, E, H). Each inner array sums to one. */
    fun probabilities(sequence: String): List<DoubleArray> {
        val seq = sequence.uppercase()
        require(seq.isNotEmpty()) { "Empty sequence" }
        require(seq.all { it.isLetter() }) { "Sequence contains non-letter characters" }
        val net = network
        return seq.indices.map { i -> forward(net, windowIndices(seq, i)) }
    }

    /** Predicted state per residue as a string of C, E and H. */
    fun predict(sequence: String): String =
        probabilities(sequence).joinToString("") { p ->
            STATES[p.indices.maxBy { p[it] }].toString()
        }

    private fun windowIndices(seq: String, center: Int): IntArray =
        IntArray(2 * WINDOW + 1) { k ->
            val j = center + k - WINDOW
            when {
                j < 0 || j >= seq.length -> PAD_INDEX
                else -> AMINO_ACIDS.indexOf(seq[j]).let { if (it < 0) X_INDEX else it }
            }
        }

    private fun forward(net: Network, window: IntArray): DoubleArray {
        // Inputs are one-hot, so the first layer is a sum of one weight row per window position.
        val pre = net.b1.copyOf()
        for (k in window.indices) {
            val row = net.w1[k * SYMBOLS + window[k]]
            for (j in 0 until net.hidden) pre[j] += row[j]
        }
        val hidden = DoubleArray(net.hidden) { max(0.0, pre[it]) }
        val logits = net.b2.copyOf()
        for (j in 0 until net.hidden) {
            val row = net.w2[j]
            for (k in 0 until net.outputs) logits[k] += hidden[j] * row[k]
        }
        val top = logits.max()
        val exps = DoubleArray(net.outputs) { exp(logits[it] - top) }
        val total = exps.sum()
        return DoubleArray(net.outputs) { exps[it] / total }
    }

    private fun load(): Network {
        val stream = SecondaryStructurePredictor::class.java.getResourceAsStream(RESOURCE)
            ?: throw IllegalStateException("Missing resource $RESOURCE")
        val lines = stream.bufferedReader().readLines()
        val (inputs, hidden, outputs) = lines[0].trim().split(Regex("\\s+")).map { it.toInt() }
        require(inputs == (2 * WINDOW + 1) * SYMBOLS) { "Unexpected input size $inputs" }
        require(outputs == STATES.length) { "Unexpected output size $outputs" }
        var line = 1
        fun row(): DoubleArray = lines[line++].split('\t').map { it.toDouble() }.toDoubleArray()
        val w1 = Array(inputs) { row().also { r -> require(r.size == hidden) } }
        val b1 = row()
        val w2 = Array(hidden) { row().also { r -> require(r.size == outputs) } }
        val b2 = row()
        return Network(inputs, hidden, outputs, w1, b1, w2, b2)
    }
}

package biokt.immunology

import kotlin.math.exp

/** EXPERIMENTAL. IFNepitope-style logistic model: probability that a peptide induces IFN-gamma in human T-cell assays.
 *
 * Features: amino-acid composition (20), dipeptide composition (400), length/25. Weights are in
 * immunology/ifng-weights.txt, trained by benchmarks/vaccine/scripts/train_ifng.py on IEDB human IFN-gamma data.
 *
 * WARNING: on a split held out by publication, this model does not beat chance (AUC about 0.47; see
 * benchmarks/vaccine/results/ifng/ifng_eval.tsv). Its scores should not be used to rank peptides or to
 * select vaccine candidates. The gradient-boosting model that scores higher was not kept, because its
 * advantage does not hold across studies. This class exists for the parity test and for further work.
 */
object IfnEpitopePredictor {
    private const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
    private const val RESOURCE = "/immunology/ifng-weights.txt"
    private const val MAX_LENGTH_SCALE = 25.0

    private val model: Pair<DoubleArray, Double> by lazy { load() }

    /** Probability of an IFN-gamma-positive result, from 0 to 1. */
    fun probability(peptide: String): Double {
        val seq = peptide.uppercase()
        require(seq.length >= 2) { "Peptide must have at least 2 residues" }
        require(seq.all { it in AMINO_ACIDS }) { "Peptide contains non-standard residues: $peptide" }
        val (weights, bias) = model
        val x = features(seq)
        var z = bias
        for (i in x.indices) z += weights[i] * x[i]
        return 1.0 / (1.0 + exp(-z))
    }

    /** Feature vector in the order used for training: amino acids, dipeptides, length. */
    internal fun features(seq: String): DoubleArray {
        val n = seq.length
        val x = DoubleArray(20 + 400 + 1)
        for (c in seq) x[AMINO_ACIDS.indexOf(c)] += 1.0 / n
        val pairs = n - 1
        for (i in 0 until pairs) {
            val a = AMINO_ACIDS.indexOf(seq[i])
            val b = AMINO_ACIDS.indexOf(seq[i + 1])
            x[20 + a * 20 + b] += 1.0 / pairs
        }
        x[420] = n / MAX_LENGTH_SCALE
        return x
    }

    private fun load(): Pair<DoubleArray, Double> {
        val stream = IfnEpitopePredictor::class.java.getResourceAsStream(RESOURCE)
            ?: throw IllegalStateException("Missing resource $RESOURCE")
        val lines = stream.bufferedReader().readLines().filter { it.isNotBlank() }
        val count = lines[0].trim().toInt()
        require(count == 421) { "Expected 421 weights, found $count" }
        val weights = DoubleArray(count) { lines[1 + it].trim().toDouble() }
        val bias = lines[1 + count].trim().toDouble()
        return weights to bias
    }
}

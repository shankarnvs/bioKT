package biokt.antigenicity

import kotlin.math.exp
import kotlin.math.log10

/** Proxy antigenicity model: probability that a protein is immunogenic, in the sense of containing at least
 * one IEDB linear peptide with a positive qualitative result (see benchmarks/vaccine/scripts/train_antigenicity.py).
 *
 * This is NOT a validated antigen predictor. The labels are proxies, the training set is one proteome
 * (Mycobacterium tuberculosis H37Rv), and the model partly learns how well a protein has been studied.
 * It is not VaxiJen and makes no claim to match its accuracy.
 *
 * Features: amino-acid composition (20), log10(length), Kyte-Doolittle autocorrelation at lags 1-5.
 * The residue scale and model weights are read from resources shared with the Python training script.
 */
object AntigenicityPredictor {
    private const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
    private const val LAGS = 5
    private const val SCALE_RESOURCE = "/antigenicity/aa-kyte-doolittle.tsv"
    private const val MODEL_RESOURCE = "/antigenicity/antigenicity-model.tsv"

    private class Model(val mean: DoubleArray, val scale: DoubleArray, val coef: DoubleArray, val intercept: Double)

    private val hydropathy: Map<Char, Double> by lazy {
        readTable(SCALE_RESOURCE).lines().filter { it.isNotBlank() && !it.startsWith("#") && !it.startsWith("aa\t") }
            .associate { line -> val f = line.split('\t'); f[0][0] to f[1].toDouble() }
    }

    private val model: Model by lazy { loadModel() }

    /** Feature vector used by the model. Length 20 + 1 + LAGS. */
    fun features(sequence: String): DoubleArray {
        val seq = sequence.uppercase()
        require(seq.length >= 6) { "Sequence too short for antigenicity features: ${seq.length}" }
        require(seq.all { it in AMINO_ACIDS }) { "Sequence contains non-standard residues" }
        val n = seq.length
        val out = DoubleArray(AMINO_ACIDS.length + 1 + LAGS)
        for ((k, aa) in AMINO_ACIDS.withIndex()) out[k] = seq.count { it == aa }.toDouble() / n
        out[AMINO_ACIDS.length] = log10(n.toDouble())
        val x = DoubleArray(n) { hydropathy.getValue(seq[it]) }
        for (lag in 1..LAGS) {
            var sum = 0.0
            for (i in 0 until n - lag) sum += x[i] * x[i + lag]
            out[AMINO_ACIDS.length + lag] = sum / (n - lag)
        }
        return out
    }

    /** Model probability that the protein is immunogenic (proxy label). */
    fun probability(sequence: String): Double {
        val f = features(sequence)
        val m = model
        var logit = m.intercept
        for (k in f.indices) logit += m.coef[k] * ((f[k] - m.mean[k]) / m.scale[k])
        return 1.0 / (1.0 + exp(-logit))
    }

    /** True when [probability] is at least 0.5. */
    fun isImmunogenic(sequence: String): Boolean = probability(sequence) >= 0.5

    private fun readTable(resource: String): String =
        AntigenicityPredictor::class.java.getResourceAsStream(resource)?.bufferedReader()?.use { it.readText() }
            ?: throw IllegalStateException("Missing resource $resource")

    private fun loadModel(): Model {
        val names = (AMINO_ACIDS.map { "comp_$it" } + "log10_length" + (1..LAGS).map { "acc_kd_lag$it" })
        val index = names.withIndex().associate { it.value to it.index }
        val mean = DoubleArray(names.size)
        val scale = DoubleArray(names.size) { 1.0 }
        val coef = DoubleArray(names.size)
        var intercept = 0.0
        for (line in readTable(MODEL_RESOURCE).lines()) {
            if (line.isBlank() || line.startsWith("#") || line.startsWith("kind\t")) continue
            val f = line.split('\t')
            when (f[0]) {
                "mean" -> mean[index.getValue(f[1])] = f[2].toDouble()
                "scale" -> scale[index.getValue(f[1])] = f[2].toDouble()
                "coef" -> coef[index.getValue(f[1])] = f[2].toDouble()
                "intercept" -> intercept = f[2].toDouble()
                else -> throw IllegalStateException("Unknown model row: $line")
            }
        }
        return Model(mean, scale, coef, intercept)
    }
}

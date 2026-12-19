package biokt.allergenicity

import kotlin.math.sqrt

/** A sequence with an optional label (1 = allergen, 0 = non-allergen). */
data class LabelledSequence(val id: String, val label: Int?, val sequence: String)

/**
 * Allergenicity predictor: auto-cross covariance (ACC) descriptors over four standardised physicochemical scales,
 * plus amino-acid composition, followed by k-nearest-neighbour voting.
 *
 * This is a reconstruction of the AllerTOP 2.0 approach (ACC descriptors and k-NN), not AllerTOP itself. The
 * AllerTOP training set and weights are not available here, so the model is trained from UniProt reviewed entries
 * (see benchmarks/vaccine/data/allergen/). Its scores are not comparable with AllerTOP's.
 *
 * Features (48): 20 composition fractions, then for each scale and lag 1..7 the mean product of standardised scale
 * values at positions i and i+lag.
 */
class AllergenPredictor private constructor(
    private val trainX: List<DoubleArray>,
    private val trainY: IntArray,
    private val mean: DoubleArray,
    private val sd: DoubleArray,
    val k: Int
) {
    /** Fraction of the k nearest training sequences (standardised ACC + composition space) that are allergens. */
    fun probability(sequence: String): Double {
        val x = standardise(features(sequence))
        val nearest = trainX.indices
            .map { it to squaredDistance(x, trainX[it]) }
            .sortedBy { it.second }
            .take(k)
        return nearest.count { trainY[it.first] == 1 }.toDouble() / k
    }

    fun isAllergen(sequence: String): Boolean = probability(sequence) >= 0.5

    private fun standardise(f: DoubleArray) = DoubleArray(f.size) { (f[it] - mean[it]) / sd[it] }

    private fun squaredDistance(a: DoubleArray, b: DoubleArray): Double {
        var s = 0.0
        for (i in a.indices) {
            val d = a[i] - b[i]
            s += d * d
        }
        return s
    }

    companion object {
        const val LAGS = 7
        const val DEFAULT_K = 7
        const val AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
        const val FEATURE_COUNT = 20 + 4 * LAGS

        // Raw scales for the 20 amino acids (same order as AMINO_ACIDS).
        // Hydropathy: Kyte & Doolittle (1982), as in antigenicity/aa-kyte-doolittle.tsv.
        private val HYDROPATHY = doubleArrayOf(1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
            1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3)
        // Side-chain volume in A^3: Zamyatnin (1972).
        private val VOLUME = doubleArrayOf(88.6, 108.5, 111.1, 138.4, 189.9, 60.1, 153.2, 166.7, 168.6, 166.7,
            162.9, 114.1, 112.7, 143.8, 173.4, 89.0, 116.1, 140.0, 227.8, 193.6)
        // Polarity: Grantham (1974).
        private val POLARITY = doubleArrayOf(8.1, 5.5, 13.0, 12.3, 5.2, 9.0, 10.4, 5.2, 11.3, 4.9,
            5.7, 11.6, 8.0, 10.5, 10.5, 9.2, 8.6, 5.9, 5.4, 6.2)
        // Net charge at pH 7 (D, E = -1; K, R = +1; H treated as neutral).
        private val CHARGE = doubleArrayOf(0.0, 0.0, -1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

        private val SCALES: List<Map<Char, Double>> = listOf(HYDROPATHY, VOLUME, POLARITY, CHARGE).map { raw ->
            val m = raw.average()
            val s = sqrt(raw.sumOf { (it - m) * (it - m) } / raw.size)
            AMINO_ACIDS.withIndex().associate { (i, c) -> c to (raw[i] - m) / s }
        }

        /** Descriptor vector of a sequence. Throws if it contains a residue outside the 20 standard amino acids. */
        fun features(sequence: String): DoubleArray {
            val n = sequence.length
            require(n > 0) { "empty sequence" }
            val out = DoubleArray(FEATURE_COUNT)
            for ((i, c) in AMINO_ACIDS.withIndex()) out[i] = sequence.count { it == c }.toDouble() / n
            for ((s, z) in SCALES.withIndex()) {
                val v = DoubleArray(n) { z[sequence[it]] ?: throw IllegalArgumentException("non-standard residue ${sequence[it]}") }
                for (lag in 1..LAGS) {
                    var sum = 0.0
                    for (i in 0 until n - lag) sum += v[i] * v[i + lag]
                    out[20 + s * LAGS + (lag - 1)] = if (n > lag) sum / (n - lag) else 0.0
                }
            }
            return out
        }

        /** Trains on labelled sequences. Feature means and deviations are taken from the training set only. */
        fun train(data: List<LabelledSequence>, k: Int = DEFAULT_K): AllergenPredictor {
            require(data.all { it.label == 0 || it.label == 1 }) { "every training sequence needs label 0 or 1" }
            require(k in 1..data.size) { "k out of range" }
            val raw = data.map { features(it.sequence) }
            val mean = DoubleArray(FEATURE_COUNT) { j -> raw.sumOf { it[j] } / raw.size }
            val sd = DoubleArray(FEATURE_COUNT) { j ->
                val v = sqrt(raw.sumOf { (it[j] - mean[j]) * (it[j] - mean[j]) } / raw.size)
                if (v < 1e-12) 1.0 else v
            }
            val x = raw.map { f -> DoubleArray(FEATURE_COUNT) { (f[it] - mean[it]) / sd[it] } }
            return AllergenPredictor(x, IntArray(data.size) { data[it].label!! }, mean, sd, k)
        }
    }
}

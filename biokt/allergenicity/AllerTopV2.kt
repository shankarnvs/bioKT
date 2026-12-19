package biokt.allergenicity

import java.io.File
import java.util.Locale
import kotlin.math.sqrt

/**
 * AllerTOP v.2 method (Dimitrov et al., J Mol Model 2014, 20:2278): five E-descriptors per residue, auto- and
 * cross-covariance (ACC) transformation at lag 5, and k-nearest-neighbours with k = 1.
 *
 * Two readings of the paper are ambiguous, so both are implemented as [Variant] options:
 *  - ordered = false: 15 terms per lag (5 auto, and cross terms for descriptor pairs j < k).
 *  - ordered = true: 25 terms per lag (5 auto, and cross terms for every ordered pair j != k).
 *  - standardise = false: raw ACC values for the distances (the paper describes no scaling).
 *  - standardise = true: each feature z-scored with training-set mean and deviation.
 * The paper's "52 x lag" and "j = 1-3" match neither reading.
 */
object AllerTopV2 {
    const val LAG = 5

    data class Variant(val ordered: Boolean, val standardise: Boolean) {
        val label: String get() = (if (ordered) "ordered-pairs" else "unordered-pairs") +
            (if (standardise) "+zscore" else "+raw")
    }

    /** E-descriptors E1..E5 per residue, from Table 1 of the paper (Venkatarajan and Braun 2001). */
    private val E: Map<Char, DoubleArray> = mapOf(
        'A' to doubleArrayOf(0.008, 0.134, -0.475, -0.039, 0.181),
        'R' to doubleArrayOf(0.171, -0.361, 0.107, -0.258, -0.364),
        'N' to doubleArrayOf(0.255, 0.038, 0.117, 0.118, -0.055),
        'D' to doubleArrayOf(0.303, -0.057, -0.014, 0.225, 0.156),
        'C' to doubleArrayOf(-0.132, 0.174, 0.070, 0.565, -0.374),
        'Q' to doubleArrayOf(0.149, -0.184, 0.030, 0.035, -0.112),
        'E' to doubleArrayOf(0.221, -0.280, -0.315, 0.157, 0.303),
        'G' to doubleArrayOf(0.218, 0.562, -0.024, 0.018, 0.106),
        'H' to doubleArrayOf(0.023, -0.177, 0.041, 0.280, -0.021),
        'I' to doubleArrayOf(-0.353, 0.071, -0.088, -0.195, -0.107),
        'L' to doubleArrayOf(-0.267, 0.018, -0.265, -0.274, 0.206),
        'K' to doubleArrayOf(0.243, -0.339, -0.044, -0.325, -0.027),
        'M' to doubleArrayOf(-0.239, -0.141, -0.155, 0.321, 0.077),
        'F' to doubleArrayOf(-0.329, -0.023, 0.072, -0.002, 0.208),
        'P' to doubleArrayOf(0.173, 0.286, 0.407, -0.215, 0.384),
        'S' to doubleArrayOf(0.199, 0.238, -0.015, -0.068, -0.196),
        'T' to doubleArrayOf(0.068, 0.147, -0.015, -0.132, -0.274),
        'W' to doubleArrayOf(-0.296, -0.186, 0.389, 0.083, 0.297),
        'Y' to doubleArrayOf(-0.141, -0.057, 0.425, -0.096, -0.091),
        'V' to doubleArrayOf(-0.274, 0.136, -0.187, -0.196, -0.299)
    )

    private fun pairs(ordered: Boolean): List<Pair<Int, Int>> =
        if (ordered) (0 until 5).flatMap { j -> (0 until 5).map { k -> j to k } }
        else (0 until 5).flatMap { j -> (j until 5).map { k -> j to k } }

    /** ACC descriptor vector at [lag]. Throws on non-standard residues or sequences not longer than lag. */
    fun features(sequence: String, lag: Int = LAG, ordered: Boolean = false): DoubleArray {
        val n = sequence.length
        require(n > lag) { "sequence shorter than lag $lag" }
        val e = Array(n) { E[sequence[it]] ?: throw IllegalArgumentException("non-standard residue ${sequence[it]}") }
        val ps = pairs(ordered)
        return DoubleArray(ps.size) { idx ->
            val (j, k) = ps[idx]
            var s = 0.0
            for (i in 0 until n - lag) s += e[i][j] * e[i + lag][k]
            s / (n - lag)
        }
    }

    /** 1-nearest-neighbour classifier over ACC vectors, with the training transform fixed at train time. */
    class Model internal constructor(
        private val x: List<DoubleArray>,
        private val y: IntArray,
        private val variant: Variant,
        private val mean: DoubleArray?,
        private val sd: DoubleArray?
    ) {
        /** Label of the nearest training sequence (0 or 1). */
        fun predict(sequence: String): Int {
            var f = features(sequence, LAG, variant.ordered)
            if (mean != null && sd != null) f = DoubleArray(f.size) { (f[it] - mean[it]) / sd[it] }
            var best = Double.MAX_VALUE
            var label = 0
            for (i in x.indices) {
                var d = 0.0
                val t = x[i]
                for (j in f.indices) {
                    val diff = f[j] - t[j]
                    d += diff * diff
                }
                if (d < best) {
                    best = d
                    label = y[i]
                }
            }
            return label
        }
    }

    fun train(data: List<LabelledSequence>, variant: Variant = Variant(false, false)): Model {
        require(data.all { it.label == 0 || it.label == 1 }) { "every training sequence needs label 0 or 1" }
        val raw = data.map { features(it.sequence, LAG, variant.ordered) }
        val labels = IntArray(data.size) { data[it].label!! }
        if (!variant.standardise) return Model(raw, labels, variant, null, null)
        val d = raw[0].size
        val mean = DoubleArray(d) { j -> raw.sumOf { it[j] } / raw.size }
        val sd = DoubleArray(d) { j ->
            val v = sqrt(raw.sumOf { (it[j] - mean[j]) * (it[j] - mean[j]) } / raw.size)
            if (v < 1e-12) 1.0 else v
        }
        val z = raw.map { f -> DoubleArray(d) { (f[it] - mean[it]) / sd[it] } }
        return Model(z, labels, variant, mean, sd)
    }

    /** Metrics of a 10-fold stratified cross-validation, in the layout of the paper's Table 2. */
    data class CvResult(val label: String, val n: Int, val sens: Double, val spec: Double, val acc: Double,
                        val ppv: Double, val f1: Double, val mcc: Double)

    fun crossValidate(data: List<LabelledSequence>, variant: Variant, folds: Int = 10, seed: Long = 42L): CvResult {
        val fold = stratifiedFolds(data, folds, seed)
        val pred = IntArray(data.size)
        for (f in 0 until folds) {
            val model = train(data.filterIndexed { i, _ -> fold[i] != f }, variant)
            for (i in data.indices) if (fold[i] == f) pred[i] = model.predict(data[i].sequence)
        }
        val labels = IntArray(data.size) { data[it].label!! }
        var tp = 0; var tn = 0; var fp = 0; var fn = 0
        for (i in data.indices) {
            when {
                pred[i] == 1 && labels[i] == 1 -> tp++
                pred[i] == 0 && labels[i] == 0 -> tn++
                pred[i] == 1 -> fp++
                else -> fn++
            }
        }
        val sens = tp.toDouble() / (tp + fn)
        val spec = tn.toDouble() / (tn + fp)
        val ppv = tp.toDouble() / (tp + fp)
        val f1 = 2 * sens * ppv / (sens + ppv)
        val mcc = (tp.toDouble() * tn - fp.toDouble() * fn) /
            sqrt((tp + fp).toDouble() * (tp + fn) * (tn + fp) * (tn + fn))
        val acc = (tp + tn).toDouble() / data.size
        return CvResult(variant.label, data.size, sens, spec, acc, ppv, f1, mcc)
    }

    /** Runs all four variants with identical folds and writes one table. */
    fun compareVariants(training: File, outDir: File) {
        val data = readTraining(training)
        val variants = listOf(Variant(false, false), Variant(false, true), Variant(true, false), Variant(true, true))
        val rows = variants.map { crossValidate(data, it) }
        outDir.mkdirs()
        val sb = StringBuilder("variant\tn\tsensitivity\tspecificity\taccuracy\tppv\tf1\tmcc\n")
        for (r in rows) sb.append(String.format(Locale.ROOT, "%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n",
            r.label, r.n, r.sens, r.spec, r.acc, r.ppv, r.f1, r.mcc))
        sb.append("paper (Table 2, 10CV)\t4854\t0.867\t0.907\t0.887\t0.903\t0.885\t0.775\n")
        File(outDir, "allertop_variants.tsv").writeText(sb.toString())
        print(sb)
        println("wrote ${File(outDir, "allertop_variants.tsv").path}")
    }

    /**
     * Two checks on the 4.7-point gap: (1) accuracy under five different fold seeds, to see whether the fold split
     * explains the gap; (2) accuracy when the whole set is subsampled to 50%, 75% and 100% (stratified), to see
     * whether training-set size explains it. Uses the best variant (ordered pairs, raw).
     */
    fun robustness(training: File, outDir: File) {
        val data = readTraining(training)
        val variant = Variant(true, false)
        val sb = StringBuilder("check\tsetting\tn\tsensitivity\tspecificity\taccuracy\tmcc\n")
        for (seed in listOf(1L, 2L, 3L, 4L, 5L)) {
            val r = crossValidate(data, variant, 10, seed)
            sb.append(String.format(Locale.ROOT, "fold_split\tseed=%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\n",
                seed, r.n, r.sens, r.spec, r.acc, r.mcc))
        }
        for (frac in listOf(0.5, 0.75, 1.0)) {
            val sub = subsample(data, frac, 42L)
            val r = crossValidate(sub, variant, 10, 42L)
            sb.append(String.format(Locale.ROOT, "dataset_size\tfraction=%.2f\t%d\t%.3f\t%.3f\t%.3f\t%.3f\n",
                frac, r.n, r.sens, r.spec, r.acc, r.mcc))
        }
        outDir.mkdirs()
        File(outDir, "allertop_robustness.tsv").writeText(sb.toString())
        print(sb)
        println("wrote ${File(outDir, "allertop_robustness.tsv").path}")
    }

    /** Stratified random subsample keeping [fraction] of each class. */
    private fun subsample(data: List<LabelledSequence>, fraction: Double, seed: Long): List<LabelledSequence> {
        val rng = java.util.Random(seed)
        val keep = HashSet<Int>()
        for (label in listOf(0, 1)) {
            val idx = data.indices.filter { data[it].label == label }.shuffled(rng)
            keep.addAll(idx.take(Math.round(idx.size * fraction).toInt()))
        }
        return data.filterIndexed { i, _ -> i in keep }
    }

    /** Trains the best variant from [compareVariants] (ordered pairs, raw) on all labelled sequences and scores FASTA queries. */
    fun score(training: File, queries: File, out: File, variant: Variant = Variant(true, false)) {
        val model = train(readTraining(training), variant)
        val sb = StringBuilder("entry\taccession\tlength\tcall\n")
        for ((entry, accession, seq) in readFasta(queries)) {
            val call = if (model.predict(seq) == 1) "allergen" else "non-allergen"
            sb.append("$entry\t$accession\t${seq.length}\t$call\n")
        }
        out.parentFile?.mkdirs()
        out.writeText(sb.toString())
        print(sb)
        println("wrote ${out.path}")
    }
}

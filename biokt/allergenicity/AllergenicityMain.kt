package biokt.allergenicity

import java.io.File
import java.util.Locale

/**
 * Command-line entry point for the allergenicity filter.
 *
 * Modes:
 *   cv <training.tsv> <outDir>                 5-fold stratified cross-validation; writes cv_metrics.tsv and cv_predictions.tsv
 *   score <training.tsv> <queries.fasta> <out.tsv>   trains on all of the training set and scores each query
 *
 * training.tsv columns: accession, label (1 allergen, 0 non-allergen), source, sequence (header line required).
 *
 * Usage (repository root, after `gradlew --offline -p biokt classes`):
 *   java -cp "biokt\build\classes\kotlin\main;biokt\build\resources\main;<kotlin-stdlib-1.9.22.jar>" biokt.allergenicity.AllergenicityMainKt cv benchmarks\vaccine\data\allergen\training.tsv benchmarks\vaccine\results\allergenicity
 */
fun main(args: Array<String>) {
    when (args.firstOrNull()) {
        "cv" -> {
            require(args.size == 3) { "usage: cv <training.tsv> <outDir>" }
            crossValidate(File(args[1]), File(args[2]))
        }
        "score" -> {
            require(args.size == 4) { "usage: score <training.tsv> <queries.fasta> <out.tsv>" }
            score(File(args[1]), File(args[2]), File(args[3]))
        }
        "allertop-cv" -> {
            require(args.size == 3) { "usage: allertop-cv <training.tsv> <outDir>" }
            AllerTopV2.compareVariants(File(args[1]), File(args[2]))
        }
        "allertop-robust" -> {
            require(args.size == 3) { "usage: allertop-robust <training.tsv> <outDir>" }
            AllerTopV2.robustness(File(args[1]), File(args[2]))
        }
        "allertop-score" -> {
            require(args.size == 4) { "usage: allertop-score <training.tsv> <queries.fasta> <out.tsv>" }
            AllerTopV2.score(File(args[1]), File(args[2]), File(args[3]))
        }
        else -> error("usage: cv | score | allertop-cv | allertop-score (see file header)")
    }
}

private const val FOLDS = 5
private const val SEED = 42L
private val K_VALUES = listOf(1, 3, 5, 7, 9, 11)

internal fun readTraining(file: File): List<LabelledSequence> =
    file.readLines().drop(1).filter { it.isNotBlank() }.map { line ->
        val cols = line.split('\t')
        LabelledSequence(cols[0], cols[1].toInt(), cols[3].uppercase(Locale.ROOT))
    }

/** Reads FASTA. UniProt headers (sp|ACC|ENTRY ...) give accession and entry name; other headers are used as the id. */
internal fun readFasta(file: File): List<Triple<String, String, String>> {
    val out = mutableListOf<Triple<String, String, String>>()
    var header: String? = null
    val seq = StringBuilder()
    fun flush() {
        val h = header ?: return
        val token = h.removePrefix(">").trim().split(' ')[0]
        val parts = token.split('|')
        val accession = if (parts.size >= 2) parts[1] else token
        val entry = if (parts.size >= 3) parts[2] else token
        out += Triple(entry, accession, seq.toString().uppercase(Locale.ROOT))
        seq.clear()
    }
    for (line in file.readLines()) {
        if (line.startsWith(">")) {
            flush()
            header = line
        } else {
            seq.append(line.trim())
        }
    }
    flush()
    return out
}

/** Fold index per training item, stratified by label, shuffled with a fixed seed. */
internal fun stratifiedFolds(data: List<LabelledSequence>, folds: Int = FOLDS, seed: Long = SEED): IntArray {
    val assignment = IntArray(data.size)
    val rng = java.util.Random(seed)
    for (label in listOf(0, 1)) {
        val idx = data.indices.filter { data[it].label == label }.shuffled(rng)
        idx.forEachIndexed { j, i -> assignment[i] = j % folds }
    }
    return assignment
}

/** ROC AUC by the Mann-Whitney statistic (ties count one half). */
private fun auc(scores: DoubleArray, labels: IntArray): Double {
    val pos = scores.indices.filter { labels[it] == 1 }
    val neg = scores.indices.filter { labels[it] == 0 }
    var wins = 0.0
    for (p in pos) for (n in neg) {
        wins += when {
            scores[p] > scores[n] -> 1.0
            scores[p] == scores[n] -> 0.5
            else -> 0.0
        }
    }
    return wins / (pos.size.toDouble() * neg.size)
}

private fun crossValidate(training: File, outDir: File) {
    val data = readTraining(training)
    val folds = stratifiedFolds(data)
    val labels = IntArray(data.size) { data[it].label!! }
    outDir.mkdirs()
    val metrics = StringBuilder("k\tn\tauc\taccuracy\tsensitivity\tspecificity\tprimary\n")
    val primary = AllergenPredictor.DEFAULT_K
    val primaryScores = DoubleArray(data.size)

    for (k in K_VALUES) {
        val scores = DoubleArray(data.size)
        for (f in 0 until FOLDS) {
            val model = AllergenPredictor.train(data.filterIndexed { i, _ -> folds[i] != f }, k)
            for (i in data.indices) if (folds[i] == f) scores[i] = model.probability(data[i].sequence)
        }
        var tp = 0; var tn = 0; var fp = 0; var fn = 0
        for (i in data.indices) {
            val predicted = if (scores[i] >= 0.5) 1 else 0
            when {
                predicted == 1 && labels[i] == 1 -> tp++
                predicted == 0 && labels[i] == 0 -> tn++
                predicted == 1 -> fp++
                else -> fn++
            }
        }
        val n = data.size
        metrics.append(String.format(Locale.ROOT, "%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%s\n",
            k, n, auc(scores, labels),
            (tp + tn).toDouble() / n,
            tp.toDouble() / (tp + fn),
            tn.toDouble() / (tn + fp),
            if (k == primary) "yes" else "no"))
        if (k == primary) scores.copyInto(primaryScores)
    }
    File(outDir, "cv_metrics.tsv").writeText(metrics.toString())

    val pred = StringBuilder("accession\tlabel\tp_allergen\tcall\n")
    for (i in data.indices) {
        val p = primaryScores[i]
        pred.append(String.format(Locale.ROOT, "%s\t%d\t%.3f\t%s\n",
            data[i].id, labels[i], p, if (p >= 0.5) "allergen" else "non-allergen"))
    }
    File(outDir, "cv_predictions.tsv").writeText(pred.toString())
    print(metrics)
    println("wrote ${File(outDir, "cv_metrics.tsv").path} and cv_predictions.tsv (primary k=$primary)")
}

private fun score(training: File, queries: File, out: File) {
    val model = AllergenPredictor.train(readTraining(training), AllergenPredictor.DEFAULT_K)
    val sb = StringBuilder("entry\taccession\tlength\tp_allergen\tcall\n")
    for ((entry, accession, seq) in readFasta(queries)) {
        val p = model.probability(seq)
        sb.append(String.format(Locale.ROOT, "%s\t%s\t%d\t%.3f\t%s\n",
            entry, accession, seq.length, p, if (p >= 0.5) "allergen" else "non-allergen"))
    }
    out.parentFile?.mkdirs()
    out.writeText(sb.toString())
    print(sb)
    println("wrote ${out.path}")
}

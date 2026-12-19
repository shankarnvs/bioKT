package biokt.signalpeptide

import biokt.structure.Esm2Encoder
import java.io.BufferedInputStream
import java.io.BufferedOutputStream
import java.io.DataInputStream
import java.io.DataOutputStream
import java.io.File
import java.io.FileInputStream
import java.io.FileOutputStream
import java.util.Locale
import java.util.concurrent.Executors
import kotlin.math.sqrt

/**
 * Command-line entry point for the signal peptide baseline.
 *
 *   eval <training.tsv> <outDir>        evaluates against UniProt annotation (columns: accession, label, signal_end, sequence)
 *   score <queries.fasta> <out.tsv>     predicts for each FASTA record
 *
 * Usage (repository root, after `gradlew --offline -p biokt classes`):
 *   java -cp "biokt\build\classes\kotlin\main;biokt\build\resources\main;<kotlin-stdlib-1.9.22.jar>" biokt.signalpeptide.SignalPeptideMainKt eval <training.tsv> <outDir>
 */
fun main(args: Array<String>) {
    when (args.firstOrNull()) {
        "eval" -> {
            require(args.size == 3) { "usage: eval <training.tsv> <outDir>" }
            evaluate(File(args[1]), File(args[2]))
        }
        "score" -> {
            require(args.size == 3) { "usage: score <queries.fasta> <out.tsv>" }
            scoreFasta(File(args[1]), File(args[2]))
        }
        "esm-cv" -> {
            require(args.size == 3) { "usage: esm-cv <training.tsv> <outDir>" }
            esmCrossValidate(File(args[1]), File(args[2]))
        }
        "esm-cv-grouped" -> {
            require(args.size == 4) { "usage: esm-cv-grouped <training.tsv> <folds.tsv> <outDir>" }
            esmGroupedCrossValidate(File(args[1]), File(args[2]), File(args[3]))
        }
        "esm-score" -> {
            require(args.size == 4) { "usage: esm-score <training.tsv> <queries.fasta> <out.tsv>" }
            esmScore(File(args[1]), File(args[2]), File(args[3]))
        }
        else -> error("usage: eval | score | esm-cv | esm-cv-grouped | esm-score (see file header)")
    }
}

private data class Labelled(val accession: String, val label: Int, val signalEnd: Int, val sequence: String)

private fun evaluate(training: File, outDir: File) {
    val rows = training.readLines().drop(1).filter { it.isNotBlank() }.map { line ->
        val c = line.split('\t')
        Labelled(c[0], c[1].toInt(), c[2].toInt(), c[3].uppercase(Locale.ROOT))
    }
    var tp = 0; var tn = 0; var fp = 0; var fn = 0
    var cleavageExact = 0; var cleavageWithin2 = 0; var cleavageTotal = 0
    val detail = StringBuilder("accession\tlabel\tsignal_end\thas_signal\tpredicted_cleavage\th_start\n")
    for (r in rows) {
        val p = SignalPeptidePredictor.predict(r.sequence)
        when {
            p.hasSignal && r.label == 1 -> tp++
            !p.hasSignal && r.label == 0 -> tn++
            p.hasSignal -> fp++
            else -> fn++
        }
        if (r.label == 1 && p.hasSignal) {
            cleavageTotal++
            val d = kotlin.math.abs(p.cleavage - r.signalEnd)
            if (d == 0) cleavageExact++
            if (d <= 2) cleavageWithin2++
        }
        detail.append("${r.accession}\t${r.label}\t${r.signalEnd}\t${p.hasSignal}\t${p.cleavage}\t${p.hStart}\n")
    }
    val sens = tp.toDouble() / (tp + fn)
    val spec = tn.toDouble() / (tn + fp)
    val acc = (tp + tn).toDouble() / rows.size
    val mcc = (tp.toDouble() * tn - fp.toDouble() * fn) /
        sqrt((tp + fp).toDouble() * (tp + fn) * (tn + fp) * (tn + fn))
    val summary = StringBuilder("metric\tvalue\n")
    summary.append(String.format(Locale.ROOT, "n\t%d\n", rows.size))
    summary.append(String.format(Locale.ROOT, "sensitivity\t%.3f\n", sens))
    summary.append(String.format(Locale.ROOT, "specificity\t%.3f\n", spec))
    summary.append(String.format(Locale.ROOT, "accuracy\t%.3f\n", acc))
    summary.append(String.format(Locale.ROOT, "mcc\t%.3f\n", mcc))
    summary.append(String.format(Locale.ROOT, "cleavage_exact_among_called_positives\t%d/%d\n", cleavageExact, cleavageTotal))
    summary.append(String.format(Locale.ROOT, "cleavage_within_2_among_called_positives\t%d/%d\n", cleavageWithin2, cleavageTotal))
    outDir.mkdirs()
    File(outDir, "signalpeptide_eval.tsv").writeText(summary.toString())
    File(outDir, "signalpeptide_eval_per_protein.tsv").writeText(detail.toString())
    print(summary)
    println("wrote ${File(outDir, "signalpeptide_eval.tsv").path}")
}

private fun readLabelled(training: File): List<Labelled> =
    training.readLines().drop(1).filter { it.isNotBlank() }.map { line ->
        val c = line.split('\t')
        Labelled(c[0], c[1].toInt(), c[2].toInt(), c[3].uppercase(Locale.ROOT))
    }

/** Worker threads for the ESM encoder. Two keeps the machine responsive on a 4-core laptop. */
private const val ESM_THREADS = 2

/** Proteins per cache chunk. A finished chunk is kept on disk, so an interrupted run resumes from it. */
private const val ESM_CHUNK = 100

/**
 * Feature vectors for every protein, computed in chunks of [ESM_CHUNK] on [ESM_THREADS] threads.
 * Each finished chunk is written to [cacheDir] and reused on the next run. Delete the directory to recompute.
 */
private fun esmFeatures(encoder: Esm2Encoder, data: List<Labelled>, cacheDir: File): List<DoubleArray> {
    cacheDir.mkdirs()
    val pool = Executors.newFixedThreadPool(ESM_THREADS)
    val out = ArrayList<DoubleArray>(data.size)
    val start = System.nanoTime()
    try {
        val chunks = (data.size + ESM_CHUNK - 1) / ESM_CHUNK
        for (c in 0 until chunks) {
            val from = c * ESM_CHUNK
            val to = minOf(data.size, from + ESM_CHUNK)
            val file = File(cacheDir, String.format(Locale.ROOT, "features_%04d.bin", c))
            val feats = if (file.exists()) {
                readFeatures(file, to - from)
            } else {
                val futures = (from until to).map { i -> pool.submit<DoubleArray> { EsmSignalPredictor.features(encoder, data[i].sequence) } }
                val computed = futures.map { it.get() }
                writeFeatures(file, computed)
                computed
            }
            out.addAll(feats)
            val seconds = (System.nanoTime() - start) / 1e9
            println(String.format(Locale.ROOT, "features %d/%d (%.0f s)", to, data.size, seconds))
            System.out.flush()
        }
    } finally {
        pool.shutdownNow()
    }
    return out
}

private fun writeFeatures(file: File, feats: List<DoubleArray>) {
    val tmp = File(file.parentFile, file.name + ".tmp")
    DataOutputStream(BufferedOutputStream(FileOutputStream(tmp))).use { o ->
        o.writeInt(feats.size)
        o.writeInt(EsmSignalPredictor.FEATURES)
        for (f in feats) for (v in f) o.writeDouble(v)
    }
    check(tmp.renameTo(file)) { "could not rename ${tmp.path}" }
}

private fun readFeatures(file: File, expected: Int): List<DoubleArray> =
    DataInputStream(BufferedInputStream(FileInputStream(file))).use { i ->
        val n = i.readInt()
        val d = i.readInt()
        require(n == expected && d == EsmSignalPredictor.FEATURES) { "cache ${file.path} has $n x $d, expected $expected x ${EsmSignalPredictor.FEATURES}" }
        List(n) { DoubleArray(d) { i.readDouble() } }
    }

private fun esmCrossValidate(training: File, outDir: File) {
    val data = readLabelled(training)
    val encoder = Esm2Encoder.load()
    val labels = data.map { it.label }
    val folds = EsmSignalPredictor.folds(labels, 5, 42L)
    // Embed each protein once; every fold reuses these feature vectors.
    val raw = esmFeatures(encoder, data, File(outDir, "esm_features_cache"))
    println("features computed for ${raw.size} proteins")
    val pred = IntArray(data.size)
    for (f in 0 until 5) {
        val trainIdx = data.indices.filter { folds[it] != f }
        val model = EsmSignalPredictor.fit(encoder, trainIdx.map { raw[it] }, trainIdx.map { labels[it] })
        for (i in data.indices) if (folds[i] == f) pred[i] = if (model.probabilityOfFeatures(raw[i]) >= 0.5) 1 else 0
        println("fold $f done")
    }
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
    val acc = (tp + tn).toDouble() / data.size
    val mcc = (tp.toDouble() * tn - fp.toDouble() * fn) /
        sqrt((tp + fp).toDouble() * (tp + fn) * (tn + fp) * (tn + fn))
    val sb = StringBuilder("method\tn\tsensitivity\tspecificity\taccuracy\tmcc\n")
    sb.append(String.format(Locale.ROOT, "ESM-2 8M mean-pooled (1-35, 36-70) + logistic regression, 5-fold CV\t%d\t%.3f\t%.3f\t%.3f\t%.3f\n",
        data.size, sens, spec, acc, mcc))
    sb.append("rule-based von Heijne baseline (same data, evaluated earlier)\t1898\t0.592\t0.955\t0.797\t0.602\n")
    outDir.mkdirs()
    File(outDir, "signalpeptide_esm_cv.tsv").writeText(sb.toString())
    print(sb)
    println("wrote ${File(outDir, "signalpeptide_esm_cv.tsv").path}")
}

/**
 * Cross-validation where each fold holds out whole groups (organisms). [folds] has columns accession, organism, fold.
 * Every training protein must have a fold; the cached ESM features are reused, so no re-embedding is needed.
 */
private fun esmGroupedCrossValidate(training: File, folds: File, outDir: File) {
    val data = readLabelled(training)
    val foldOf = folds.readLines().drop(1).filter { it.isNotBlank() }.associate { line ->
        val c = line.split('\t')
        c[0] to c[2].toInt()
    }
    val fold = IntArray(data.size) { i -> foldOf[data[i].accession] ?: error("no fold for ${data[i].accession}") }
    val nFolds = fold.max() + 1
    val labels = data.map { it.label }
    val encoder = Esm2Encoder.load()
    val raw = esmFeatures(encoder, data, File(outDir, "esm_features_cache"))
    println("features computed for ${raw.size} proteins")
    val pred = IntArray(data.size)
    val prob = DoubleArray(data.size)
    for (f in 0 until nFolds) {
        val trainIdx = data.indices.filter { fold[it] != f }
        val model = EsmSignalPredictor.fit(encoder, trainIdx.map { raw[it] }, trainIdx.map { labels[it] })
        for (i in data.indices) if (fold[i] == f) {
            prob[i] = model.probabilityOfFeatures(raw[i])
            pred[i] = if (prob[i] >= 0.5) 1 else 0
        }
        println("fold $f done (held-out n=${fold.count { it == f }})")
    }
    outDir.mkdirs()
    val predSb = StringBuilder("accession\tlabel\tfold\tp_signal\tpred\n")
    for (i in data.indices) {
        predSb.append(String.format(Locale.ROOT, "%s\t%d\t%d\t%.4f\t%d\n", data[i].accession, labels[i], fold[i], prob[i], pred[i]))
    }
    File(outDir, "signalpeptide_esm_cv_grouped_predictions.tsv").writeText(predSb.toString())
    val sb = StringBuilder("fold\tn_test\tsensitivity\tspecificity\taccuracy\n")
    var tp = 0; var tn = 0; var fp = 0; var fn = 0
    for (f in 0 until nFolds) {
        var ftp = 0; var ftn = 0; var ffp = 0; var ffn = 0
        for (i in data.indices) if (fold[i] == f) {
            when {
                pred[i] == 1 && labels[i] == 1 -> ftp++
                pred[i] == 0 && labels[i] == 0 -> ftn++
                pred[i] == 1 -> ffp++
                else -> ffn++
            }
        }
        tp += ftp; tn += ftn; fp += ffp; fn += ffn
        val n = ftp + ftn + ffp + ffn
        sb.append(String.format(Locale.ROOT, "%d\t%d\t%.3f\t%.3f\t%.3f\n", f, n,
            ftp.toDouble() / maxOf(1, ftp + ffn), ftn.toDouble() / maxOf(1, ftn + ffp), (ftp + ftn).toDouble() / n))
    }
    val sens = tp.toDouble() / (tp + fn)
    val spec = tn.toDouble() / (tn + fp)
    val acc = (tp + tn).toDouble() / data.size
    val mcc = (tp.toDouble() * tn - fp.toDouble() * fn) /
        sqrt((tp + fp).toDouble() * (tp + fn) * (tn + fp) * (tn + fn))
    sb.append(String.format(Locale.ROOT, "pooled\t%d\t%.3f\t%.3f\t%.3f\tmcc=%.3f\n", data.size, sens, spec, acc, mcc))
    outDir.mkdirs()
    File(outDir, "signalpeptide_esm_cv_grouped.tsv").writeText(sb.toString())
    print(sb)
    println("wrote ${File(outDir, "signalpeptide_esm_cv_grouped.tsv").path}")
}

private fun esmScore(training: File, queries: File, out: File) {
    val data = readLabelled(training)
    val encoder = Esm2Encoder.load()
    // Reuses the cache written by esm-cv / esm-cv-grouped when it exists (same training order).
    val raw = esmFeatures(encoder, data, File(out.parentFile ?: File("."), "esm_features_cache"))
    val model = EsmSignalPredictor.fit(encoder, raw, data.map { it.label })
    val sb = StringBuilder("entry\tlength\tp_signal\thas_signal\n")
    var header: String? = null
    val seq = StringBuilder()
    fun flush() {
        val h = header ?: return
        val entry = h.removePrefix(">").trim().split(' ')[0].split('|').let { if (it.size >= 3) it[2] else it[0] }
        val s = seq.toString()
        val p = model.probability(s)
        sb.append(String.format(Locale.ROOT, "%s\t%d\t%.3f\t%s\n", entry, s.length, p, p >= 0.5))
        seq.clear()
    }
    for (line in queries.readLines()) {
        if (line.startsWith(">")) {
            flush()
            header = line
        } else {
            seq.append(line.trim())
        }
    }
    flush()
    out.parentFile?.mkdirs()
    out.writeText(sb.toString())
    print(sb)
    println("wrote ${out.path}")
}

private fun scoreFasta(queries: File, out: File) {
    val sb = StringBuilder("entry\tlength\thas_signal\tcleavage\th_start\n")
    var header: String? = null
    val seq = StringBuilder()
    fun flush() {
        val h = header ?: return
        val entry = h.removePrefix(">").trim().split(' ')[0].split('|').let { if (it.size >= 3) it[2] else it[0] }
        val s = seq.toString()
        val p = SignalPeptidePredictor.predict(s)
        sb.append("$entry\t${s.length}\t${p.hasSignal}\t${p.cleavage}\t${p.hStart}\n")
        seq.clear()
    }
    for (line in queries.readLines()) {
        if (line.startsWith(">")) {
            flush()
            header = line
        } else {
            seq.append(line.trim())
        }
    }
    flush()
    out.parentFile?.mkdirs()
    out.writeText(sb.toString())
    print(sb)
    println("wrote ${out.path}")
}

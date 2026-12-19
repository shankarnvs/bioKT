package biokt.modeling

import java.io.File
import java.util.Locale

/** Reads the first record of a FASTA file. Whitespace and digits in the sequence are removed. */
fun readFastaFirst(file: File): Pair<String, String> {
    val lines = file.readLines()
    val header = lines.firstOrNull { it.startsWith(">") }
        ?: error("No FASTA header in ${file.path}")
    val id = header.drop(1).trim().split(Regex("\\s+")).first()
    val body = lines.dropWhile { !it.startsWith(">") }.drop(1).takeWhile { !it.startsWith(">") }
    val sequence = body.joinToString("").filter { it.isLetter() }.uppercase(Locale.ROOT)
    require(sequence.isNotEmpty()) { "Empty sequence in ${file.path}" }
    return id to sequence
}

/**
 * Template-based model for one query sequence.
 * Usage: TemplateModelingCliKt <query.fasta> <template folder> <output folder>
 *
 * Writes the model as <id>_model.pdb, the best hits as hits.tsv, and a plain-text report.txt.
 * A model is written even when its identity is low; the report states its reliability.
 */
fun main(args: Array<String>) {
    require(args.size >= 3) { "Usage: TemplateModelingCliKt <query.fasta> <template folder> <output folder>" }
    val (queryId, query) = readFastaFirst(File(args[0]))
    val library = TemplateLibrary.load(File(args[1]))
    require(library.templates.isNotEmpty()) { "No usable templates in ${args[1]}" }
    val outDir = File(args[2]).apply { mkdirs() }

    val hits = TemplateModeling.search(query, library)
    val best = hits.first()
    require(best.pairs.isNotEmpty()) { "No local alignment found for $queryId" }

    val hitsTsv = StringBuilder("rank\ttemplate\tchain\tscore\tidentity\tcoverage\ttemplate_length\n")
    hits.take(10).forEachIndexed { rank, h ->
        hitsTsv.append(String.format(Locale.ROOT, "%d\t%s\t%c\t%d\t%.3f\t%.3f\t%d\n",
            rank + 1, h.template.id, h.template.chain, h.score, h.identity, h.coverage, h.template.sequence.length))
    }
    File(outDir, "hits.tsv").writeText(hitsTsv.toString())

    // UniProt headers contain '|', which is not allowed in Windows file names.
    val safeId = queryId.replace(Regex("[^A-Za-z0-9._-]"), "_")
    val modelFile = File(outDir, "${safeId}_model.pdb")
    TemplateModeling.writeModel(query, best, modelFile)

    val reliability = Reliability.of(best.identity)
    val unmodelled = TemplateModeling.toRanges(TemplateModeling.unmodelled(best))
    val report = buildString {
        appendLine("Template-based model: $queryId")
        appendLine("Query length: ${query.length} residues")
        appendLine("Template: ${best.template.id} chain ${best.template.chain} (${best.template.file.path})")
        appendLine("Template length: ${best.template.sequence.length} residues (with N, CA, C)")
        appendLine("Local alignment score: ${best.score}")
        appendLine(String.format(Locale.ROOT, "Identity over aligned positions: %.1f%%", best.identity * 100))
        appendLine(String.format(Locale.ROOT, "Query coverage: %.1f%% (%d of %d residues)",
            best.coverage * 100, best.pairs.size, query.length))
        appendLine("Reliability: ${reliability.label}")
        appendLine("Unmodelled query residues (1-based): ${if (unmodelled.isEmpty()) "none" else unmodelled.joinToString(", ")}")
        appendLine("Modelled: backbone N, CA, C, O copied from the template. Side chains are not modelled.")
        appendLine("B-factor column is 0.00: it does not hold pLDDT for a template-based model.")
        appendLine("Templates loaded: ${library.templates.size}; files skipped: ${library.skipped.size}")
        library.skipped.take(20).forEach { appendLine("  skipped: $it") }
    }
    File(outDir, "report.txt").writeText(report)
    print(report)
    println("Wrote ${modelFile.path}")
}

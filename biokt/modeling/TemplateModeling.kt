package biokt.modeling

import biokt.ScoringMatrices
import biokt.structure.PdbResidue
import biokt.structure.PdbStructure
import java.io.File
import java.util.Locale

/** Residue-name conversions. Unknown names map to 'X'. MSE (selenomethionine) is read as methionine. */
object ResidueCodes {
    private val oneLetter = mapOf(
        "ALA" to 'A', "ARG" to 'R', "ASN" to 'N', "ASP" to 'D', "CYS" to 'C', "GLN" to 'Q', "GLU" to 'E',
        "GLY" to 'G', "HIS" to 'H', "ILE" to 'I', "LEU" to 'L', "LYS" to 'K', "MET" to 'M', "MSE" to 'M',
        "PHE" to 'F', "PRO" to 'P', "SER" to 'S', "THR" to 'T', "TRP" to 'W', "TYR" to 'Y', "VAL" to 'V')
    private val threeLetter: Map<Char, String> = oneLetter.filterKeys { it != "MSE" }
        .entries.associate { (name, code) -> code to name }

    fun toOneLetter(resName: String): Char = oneLetter[resName.uppercase(Locale.ROOT)] ?: 'X'
    fun toThreeLetter(code: Char): String = threeLetter[code] ?: "UNK"
}

/** One chain that can serve as a template. Every residue in [residues] has N, CA and C atoms. */
class Template(val id: String, val file: File, val chain: Char, val residues: List<PdbResidue>) {
    val sequence: String = residues.joinToString("") { ResidueCodes.toOneLetter(it.resName).toString() }
}

/** Templates found in a folder, plus the files that could not be read. */
class TemplateLibrary(val templates: List<Template>, val skipped: List<String>) {
    companion object {
        /** Loads every .pdb file under [folder], recursively. Files that fail to parse are listed in [skipped]. */
        fun load(folder: File): TemplateLibrary {
            require(folder.isDirectory) { "Not a folder: ${folder.path}" }
            val templates = ArrayList<Template>()
            val skipped = ArrayList<String>()
            val files = folder.walkTopDown()
                .filter { it.isFile && it.extension.equals("pdb", ignoreCase = true) }
                .sortedBy { it.path }
                .toList()
            for (file in files) {
                val structure = try {
                    PdbStructure.read(file)
                } catch (e: Exception) {
                    skipped += "${file.name}: ${e.message}"
                    continue
                }
                for (chain in structure.chains) {
                    val usable = structure.chain(chain).filter {
                        it.atom("N") != null && it.atom("CA") != null && it.atom("C") != null
                    }
                    if (usable.isEmpty()) continue
                    templates += Template(file.nameWithoutExtension, file, chain, usable)
                }
            }
            return TemplateLibrary(templates, skipped)
        }
    }
}

/** A local alignment of the query against one template. [pairs] holds 0-based (query, template) index pairs. */
class TemplateHit(val template: Template, val score: Int, val pairs: List<Pair<Int, Int>>, val query: String) {
    val queryLength: Int get() = query.length
    /** Identical residues over aligned positions. */
    val identity: Double = if (pairs.isEmpty()) 0.0
        else pairs.count { (q, t) -> query[q] == template.sequence[t] }.toDouble() / pairs.size
    /** Fraction of the query covered by aligned positions. */
    val coverage: Double = if (query.isEmpty()) 0.0 else pairs.size.toDouble() / query.length
}

/** How much a template-based model can be trusted, from sequence identity over the aligned positions. */
enum class Reliability(val label: String) {
    UNRELIABLE("unreliable (identity below 30%)"),
    CAUTION("caution (identity 30-40%)"),
    USABLE("usable (identity 40% or more)");

    companion object {
        fun of(identity: Double): Reliability = when {
            identity < 0.30 -> UNRELIABLE
            identity < 0.40 -> CAUTION
            else -> USABLE
        }
    }
}

object TemplateModeling {
    /** Linear gap penalty. BLOSUM62 scores are on the half-bit scale, so -8 is a moderate choice. */
    const val GAP_PENALTY = -8

    private val blosum: Array<IntArray> = Array(128) { IntArray(128) { -1 } }.also { table ->
        for ((pair, score) in ScoringMatrices.BLOSUM62) {
            val (a, b) = pair
            if (a.code < 128 && b.code < 128) table[a.code][b.code] = score
        }
    }

    private fun substitution(a: Char, b: Char): Int =
        if (a.code < 128 && b.code < 128) blosum[a.code][b.code] else -1

    /** Smith-Waterman local alignment with BLOSUM62 and a linear gap penalty. Returns aligned index pairs only. */
    fun align(query: String, subject: String, gap: Int = GAP_PENALTY): Pair<Int, List<Pair<Int, Int>>> {
        val m = query.length
        val n = subject.length
        val h = Array(m + 1) { IntArray(n + 1) }
        var best = 0
        var bestI = 0
        var bestJ = 0
        for (i in 1..m) for (j in 1..n) {
            val diag = h[i - 1][j - 1] + substitution(query[i - 1], subject[j - 1])
            val up = h[i - 1][j] + gap
            val left = h[i][j - 1] + gap
            val v = maxOf(0, diag, up, left)
            h[i][j] = v
            if (v > best) { best = v; bestI = i; bestJ = j }
        }
        val pairs = ArrayList<Pair<Int, Int>>()
        var i = bestI
        var j = bestJ
        while (i > 0 && j > 0 && h[i][j] > 0) {
            when {
                h[i][j] == h[i - 1][j - 1] + substitution(query[i - 1], subject[j - 1]) -> {
                    pairs += (i - 1) to (j - 1); i--; j--
                }
                h[i][j] == h[i - 1][j] + gap -> i--
                else -> j--
            }
        }
        pairs.reverse()
        return best to pairs
    }

    /** Aligns the query to every template and returns hits ranked by alignment score, best first. */
    fun search(query: String, library: TemplateLibrary): List<TemplateHit> {
        require(query.isNotEmpty()) { "Empty query sequence" }
        return library.templates
            .map { t ->
                val (score, pairs) = align(query, t.sequence)
                TemplateHit(t, score, pairs, query)
            }
            .sortedWith(compareByDescending<TemplateHit> { it.score }.thenByDescending { it.identity })
    }

    /** Query positions (0-based) that no aligned template residue covers. */
    fun unmodelled(hit: TemplateHit): List<Int> {
        val covered = hit.pairs.map { it.first }.toSet()
        return (0 until hit.queryLength).filter { it !in covered }
    }

    /** Collapses sorted 0-based indices into 1-based inclusive ranges such as "1-5" or "52". */
    fun toRanges(indices: List<Int>): List<String> {
        if (indices.isEmpty()) return emptyList()
        val out = ArrayList<String>()
        var start = indices[0]
        var prev = indices[0]
        for (k in indices.drop(1)) {
            if (k == prev + 1) { prev = k; continue }
            out += rangeText(start, prev)
            start = k
            prev = k
        }
        out += rangeText(start, prev)
        return out
    }

    private fun rangeText(start: Int, end: Int): String =
        if (start == end) "${start + 1}" else "${start + 1}-${end + 1}"

    /**
     * Writes the template-based model as a PDB file. Only the aligned query positions are written.
     * Each one gets N, CA, C and O (where the template has them) copied from the template residue,
     * renamed to the query residue. Side chains are not modelled. The B-factor column is 0.00,
     * because it does not hold pLDDT for a template-based model.
     */
    fun writeModel(query: String, hit: TemplateHit, file: File) {
        val sb = StringBuilder()
        var serial = 0
        for ((q, t) in hit.pairs) {
            val residue = hit.template.residues[t]
            val resName = ResidueCodes.toThreeLetter(query[q])
            for (name in listOf("N", "CA", "C", "O")) {
                val p = residue.atom(name) ?: continue
                serial++
                sb.append(String.format(Locale.ROOT, "ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n",
                    serial, " $name".padEnd(4), resName, q + 1, p.x, p.y, p.z, 1.0, 0.0, name.take(1)))
            }
        }
        sb.append("END\n")
        file.writeText(sb.toString())
    }
}

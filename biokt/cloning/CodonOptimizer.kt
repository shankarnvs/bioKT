package biokt.cloning

import biokt.ProteinSequence
import kotlin.math.exp
import kotlin.math.ln

/** Result of codon optimization. [cai] is the Codon Adaptation Index over sense codons (Sharp & Li, 1987),
 * computed against the same host table. [warnings] lists soft constraints that could not be met.
 */
data class OptimizedCds(
    val dna: String,
    val cai: Double,
    val gcFraction: Double,
    val warnings: List<String>
)

object CodonOptimizer {
    /** Maximum run of identical bases allowed when a synonymous alternative exists. */
    const val MAX_HOMOPOLYMER = 4

    /** Tables built from fewer codons than this are flagged in [OptimizedCds.warnings]. */
    const val RELIABLE_CODON_COUNT = 100_000L

    /** Back-translates [protein] with the most frequent host codon for each residue.
     *
     * Hard constraint: none of [avoidSequences] (or their reverse complements) may occur anywhere in the
     * CDS, including across codon boundaries; if a residue has no admissible synonym the call fails.
     * Soft constraint: avoid runs longer than [MAX_HOMOPOLYMER]; reported in [OptimizedCds.warnings] if unmet.
     */
    fun optimize(
        protein: ProteinSequence,
        usage: CodonUsage,
        avoidSequences: List<String> = emptyList(),
        includeStop: Boolean = true
    ): OptimizedCds {
        val residues = protein.sequence.trimEnd('*')
        require(residues.isNotEmpty() && residues.all { it in "ACDEFGHIKLMNPQRSTVWY" }) {
            "Protein must contain only standard amino acids"
        }
        val forbidden = avoidSequences.flatMap { listOf(it.uppercase(), reverseComplement(it.uppercase())) }.toSet()
        require(forbidden.all { s -> s.isNotEmpty() && s.all { it in "ACGT" } }) { "Avoid sequences must be ACGT" }
        val maxForbidden = forbidden.maxOfOrNull { it.length } ?: 0

        val out = StringBuilder()
        val warnings = mutableListOf<String>()
        if (usage.codonCount < RELIABLE_CODON_COUNT) {
            warnings += "Host table ${usage.name} is based on only ${usage.codonCount} codons; frequencies are unreliable"
        }
        val codons = residues.map { it } + if (includeStop) listOf('*') else emptyList()
        for ((index, aa) in codons.withIndex()) {
            val candidates = usage.synonyms(aa)
            val admissible = candidates.filter { codon ->
                val tail = out.takeLast(maxOf(0, maxForbidden - 1)).toString() + codon
                forbidden.none { tail.contains(it) }
            }
            if (admissible.isEmpty()) {
                throw IllegalStateException("No codon for residue $aa at position ${index + 1} avoids the requested sites")
            }
            val chosen = admissible.firstOrNull { !createsLongRun(out, it) } ?: admissible.first().also {
                warnings += "Homopolymer run longer than $MAX_HOMOPOLYMER at codon ${index + 1}"
            }
            out.append(chosen)
        }
        val dna = out.toString()
        return OptimizedCds(dna, cai(dna, usage, includeStop), gc(dna), warnings.distinct())
    }

    /** Codon Adaptation Index: geometric mean of relative adaptiveness over sense codons.
     * Stop codons and single-codon amino acids (M, W) are excluded from the calculation.
     */
    fun cai(dna: String, usage: CodonUsage, includeStop: Boolean = true): Double {
        val codons = dna.chunked(3).filter { it.length == 3 && (includeStop || usage.aminoAcid(it) != '*') }
        val sense = codons.filter { usage.aminoAcid(it) != '*' && usage.synonyms(usage.aminoAcid(it)).size > 1 }
        if (sense.isEmpty()) return 1.0
        return exp(sense.sumOf { ln(usage.relativeAdaptiveness(it)) } / sense.size)
    }

    fun gc(dna: String): Double = if (dna.isEmpty()) 0.0 else dna.count { it == 'G' || it == 'C' }.toDouble() / dna.length

    internal fun reverseComplement(s: String): String =
        s.reversed().map { when (it) { 'A' -> 'T'; 'T' -> 'A'; 'G' -> 'C'; 'C' -> 'G'; else -> it } }.joinToString("")

    private fun createsLongRun(prefix: CharSequence, codon: String): Boolean {
        val joined = prefix.takeLast(MAX_HOMOPOLYMER) .toString() + codon
        return (0..joined.length - MAX_HOMOPOLYMER - 1).any { i ->
            val window = joined.substring(i, i + MAX_HOMOPOLYMER + 1)
            window.all { it == window[0] }
        }
    }
}

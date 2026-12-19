package biokt.epitope

import biokt.FeatureExtractor
import biokt.ProteinSequence

/** Rules applied to candidate epitopes. Defaults reject very short/long runs, weak scores,
 * overlap with predicted membrane regions and sequons (N-X-[ST], X not P).
 */
data class EpitopeFilter(
    val minLength: Int = 5,
    val maxLength: Int = 25,
    val minScore: Double = Double.NEGATIVE_INFINITY,
    val excludeMembrane: Boolean = true,
    val excludeGlycosylationSites: Boolean = false,
    val removeOverlaps: Boolean = true
) {
    init {
        require(minLength >= 1 && maxLength >= minLength) { "Invalid length bounds" }
        require(!minScore.isNaN())
    }

    /** Returns surviving candidates sorted by start position. When [removeOverlaps] is set,
     * higher-scoring candidates win over overlapping lower-scoring ones.
     */
    fun apply(sequence: ProteinSequence, candidates: List<EpitopeCandidate>): List<EpitopeCandidate> {
        val membrane = if (excludeMembrane) FeatureExtractor.membraneCandidateRegions(sequence) else emptyList()
        val sequons = if (excludeGlycosylationSites) glycosylationSites(sequence.sequence) else emptySet()
        val kept = candidates
            .filter { it.range.count() in minLength..maxLength && it.score >= minScore }
            .filter { c -> membrane.none { overlaps(it, c.range) } }
            .filter { c -> sequons.none { it in c.range } }
            .sortedByDescending { it.score }
            .let { sorted ->
                if (!removeOverlaps) sorted
                else sorted.fold(mutableListOf<EpitopeCandidate>()) { acc, c ->
                    if (acc.none { overlaps(it.range, c.range) }) acc += c
                    acc
                }
            }
        return kept.sortedBy { it.range.first }
    }

    companion object {
        /** Zero-based start indices of N-X-[ST] sequons where X is not proline. */
        fun glycosylationSites(seq: String): Set<Int> =
            (0..seq.length - 3).filter { i ->
                seq[i] == 'N' && seq[i + 1] != 'P' && (seq[i + 2] == 'S' || seq[i + 2] == 'T')
            }.flatMap { listOf(it, it + 1, it + 2) }.toSet()

        private fun overlaps(a: IntRange, b: IntRange) = a.first <= b.last && b.first <= a.last
    }
}

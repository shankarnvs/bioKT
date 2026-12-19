package biokt.epitope

import biokt.ProteinSequence
import kotlin.test.*

class EpitopeTest {
    @Test fun windowScoreIsTheMeanOfTheWindowOnParkerScale() {
        // Parker hydrophilicity of D is 10.0, so a homopolymer window averages to 10.0.
        assertEquals(listOf(10.0), EpitopePredictor.windowScores(ProteinSequence("D".repeat(7))))
        assertTrue(EpitopePredictor.windowScores(ProteinSequence("D".repeat(6))).isEmpty())
    }

    @Test fun predictsContiguousHydrophilicRunAndExcludesHydrophobicFlanks() {
        // Windows starting at residues 8..17 average at least 1.0; hand-checked boundaries.
        val sequence = ProteinSequence("L".repeat(10) + "DEKRDEKRDEKR" + "L".repeat(10))
        val candidates = EpitopePredictor.predict(sequence)
        assertEquals(1, candidates.size)
        assertEquals(8..23, candidates[0].range)
        assertEquals(sequence.sequence.substring(8, 24), candidates[0].sequence)
        assertTrue(candidates[0].score >= EpitopePredictor.DEFAULT_THRESHOLD)
    }

    @Test fun hydrophobicSequenceHasNoCandidates() {
        assertTrue(EpitopePredictor.predict(ProteinSequence("F".repeat(30))).isEmpty())
    }

    @Test fun rejectsInvalidWindow() {
        assertFailsWith<IllegalArgumentException> {
            EpitopePredictor.windowScores(ProteinSequence("DDDDDDD"), window = 4)
        }
    }

    @Test fun findsNonProlineSequons() {
        assertEquals(setOf(0, 1, 2), EpitopeFilter.glycosylationSites("NGSAAAA"))
        assertEquals(setOf(0, 1, 2), EpitopeFilter.glycosylationSites("NGTAAAA"))
        assertTrue(EpitopeFilter.glycosylationSites("NPSAAAA").isEmpty())
    }

    @Test fun filtersByLengthScoreAndSortsByPosition() {
        val seq = ProteinSequence("D".repeat(60))
        val candidates = listOf(
            EpitopeCandidate(30..39, "", 2.0),
            EpitopeCandidate(0..2, "", 9.0),      // too short
            EpitopeCandidate(10..19, "", 0.5),    // below minScore
            EpitopeCandidate(50..58, "", 3.0)
        )
        val kept = EpitopeFilter(minScore = 1.0, removeOverlaps = false).apply(seq, candidates)
        assertEquals(listOf(30..39, 50..58), kept.map { it.range })
    }

    @Test fun overlapRemovalKeepsHigherScoringCandidate() {
        val seq = ProteinSequence("D".repeat(40))
        val candidates = listOf(
            EpitopeCandidate(5..14, "", 2.0),
            EpitopeCandidate(10..19, "", 4.0)
        )
        val kept = EpitopeFilter().apply(seq, candidates)
        assertEquals(listOf(10..19), kept.map { it.range })
    }

    @Test fun excludesCandidatesInsideMembraneRegions() {
        // Same construction as LocalMembraneFeaturesTest: membrane candidates at 0..27 and 50..77.
        val segment = "I".repeat(19)
        val seq = ProteinSequence(segment + "D".repeat(40) + segment)
        val candidates = listOf(
            EpitopeCandidate(5..12, "", 5.0),
            EpitopeCandidate(35..40, "", 3.0)
        )
        val kept = EpitopeFilter(removeOverlaps = false).apply(seq, candidates)
        assertEquals(listOf(35..40), kept.map { it.range })
    }

    @Test fun optionallyExcludesGlycosylatedCandidates() {
        val seq = ProteinSequence("D".repeat(10) + "NGS" + "D".repeat(10))
        val candidates = listOf(EpitopeCandidate(8..14, "", 3.0), EpitopeCandidate(0..6, "", 3.0))
        val filter = EpitopeFilter(excludeGlycosylationSites = true, removeOverlaps = false)
        assertEquals(listOf(0..6), filter.apply(seq, candidates).map { it.range })
    }
}

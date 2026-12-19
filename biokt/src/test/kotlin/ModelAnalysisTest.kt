package biokt.structure

import java.io.File
import kotlin.test.*

class ModelAnalysisTest {
    private val crambin by lazy { PdbStructure.read(File("src/test/resources/1CRN.pdb")) }

    @Test fun plddtSummaryUsesAlphaFoldThresholds() {
        val s = ModelAnalysis.plddtSummary(listOf(95.0, 90.0, 75.0, 60.0))
        assertEquals(4, s.residues)
        assertEquals(80.0, s.mean, 1e-12)
        assertEquals(0.75, s.fractionAtLeast70, 1e-12)
        assertEquals(0.5, s.fractionAtLeast90, 1e-12)
        assertFailsWith<IllegalArgumentException> { ModelAnalysis.plddtSummary(emptyList()) }
    }

    @Test fun crambinChainAnalysisIsConsistent() {
        val chain = crambin.chains.first()
        val result = ModelAnalysis.analyzeChain(crambin, chain)
        val calphas = crambin.caCoordinates(chain)
        assertEquals(calphas.size, result.residueIds.size)
        assertEquals(calphas.size, result.msf.size)
        assertEquals(calphas.size, result.plddt.size)
        assertTrue(result.contacts > 0)
        assertTrue(result.zeroModes >= 6, "rigid-body modes should be at least 6, got ${result.zeroModes}")
        assertTrue(result.slowestEigenvalue > 0 && result.slowestEigenvalue.isFinite())
        // Relative MSF is normalized to mean one across residues.
        assertEquals(1.0, result.msf.average(), 1e-9)
        assertTrue(result.msf.all { it >= 0 })
    }

    @Test fun residuesWithoutCalphaAreSkippedAndTooShortChainRejected() {
        val lines = listOf(
            "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 50.00           N",
            "ATOM      2  CA  GLY A   1       1.000   0.000   0.000  1.00 50.00           C",
            "ATOM      3  N   ALA A   2       4.000   0.000   0.000  1.00 60.00           N"
        )
        val s = PdbStructure.parse(lines)
        assertFailsWith<IllegalArgumentException> { ModelAnalysis.analyzeChain(s, 'A') }
    }
}

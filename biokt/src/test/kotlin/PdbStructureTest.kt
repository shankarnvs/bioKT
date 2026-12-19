package biokt.structure

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class PdbStructureTest {
    private val crambin by lazy { PdbStructure.read(File("src/test/resources/1CRN.pdb")) }

    @Test fun parsesCrambinResiduesAndChain() {
        assertEquals(listOf('A'), crambin.chains)
        val residues = crambin.chain('A')
        assertEquals(46, residues.size)
        assertEquals("THR", residues.first().resName)
        assertEquals("A:1", residues.first().id)
        assertEquals("ASN", residues.last().resName)
    }

    @Test fun readsCoordinatesAndBfactorFromColumns() {
        val ca1 = crambin.chain('A').first().atoms.getValue("CA")
        assertEquals(Point3D(16.967, 12.784, 4.338), ca1.position)
        assertEquals(10.80, ca1.tempFactor, 1e-9)
        assertEquals("C", ca1.element)
    }

    @Test fun backboneAndCaCoordinatesMatchResidueCount() {
        assertEquals(46, crambin.caCoordinates('A').size)
        val backbone = crambin.backbone('A')
        assertEquals(46, backbone.size)
        assertTrue(backbone.all { it.n != null && it.ca != null && it.c != null })
        // Feeds the existing backbone checks without changing them.
        val report = BackboneValidation.inspect(backbone.take(3))
        assertTrue(report.bondLengths.isNotEmpty())
    }

    @Test fun plddtReadsTheBfactorColumnPerResidue() {
        assertEquals(46, crambin.plddt('A').size)
        assertEquals(10.80, crambin.plddt('A').first(), 1e-9)
    }

    @Test fun keepsFirstAlternateLocationAndIgnoresHetatm() {
        val lines = listOf(
            "ATOM      1  CA AGLY A   1      1.000   2.000   3.000  0.60 75.00           C",
            "ATOM      2  CA BGLY A   1      9.000   9.000   9.000  0.40 20.00           C",
            "HETATM    3  O   HOH A 101      5.000   5.000   5.000  1.00 30.00           O",
            "ATOM      4  CA  ALA A   2      4.000   5.000   6.000  1.00 88.50           C"
        )
        val s = PdbStructure.parse(lines)
        assertEquals(2, s.chain('A').size)
        assertEquals(Point3D(1.0, 2.0, 3.0), s.chain('A')[0].atom("CA"))
        assertEquals(listOf(75.0, 88.5), s.plddt('A'))
    }

    @Test fun rejectsTruncatedRecords() {
        assertFailsWith<IllegalArgumentException> { PdbStructure.parse(listOf("ATOM      1  CA  GLY A   1")) }
    }
}

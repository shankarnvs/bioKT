package biokt.structure

import kotlin.test.*

class CrambinGeometryTest {
    // PDB 1CRN, chain A, Thr1. https://files.rcsb.org/view/1CRN.pdb
    @Test fun genericReferenceScreenOnObservedAndDisplacedCoordinates() {
        val thr = BackboneResidue("A:1", Point3D(17.047, 14.099, 3.625),
            Point3D(16.967, 12.784, 4.338), Point3D(15.685, 12.755, 5.133))
        val observed = BackboneValidation.inspect(listOf(thr))
        assertEquals(1.49799666221257, observed.bondLengths.first().lengthAngstrom, 1e-10)
        assertTrue(observed.genericBondOutliers(5.0).isEmpty())
        val displaced = thr.copy(n = Point3D(18.047, 14.099, 3.625))
        val flagged = BackboneValidation.inspect(listOf(displaced)).genericBondOutliers(5.0)
        assertEquals(listOf("A:1/N"), flagged.map { it.from })
    }
}

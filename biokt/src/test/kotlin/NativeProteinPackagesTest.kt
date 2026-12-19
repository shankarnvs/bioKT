package biokt

import biokt.docking.*
import biokt.structure.*
import biokt.screening.ProteinScreen
import kotlin.test.*

class NativeProteinPackagesTest {
    private fun point(x: Double) = Point3D(x, 0.0, 0.0)

    @Test fun missingAtomsAndInterResidueDistance() {
        val report = BackboneValidation.inspect(listOf(
            BackboneResidue("A1", null, point(0.0), point(1.5)),
            BackboneResidue("A2", point(2.8), null, null)
        ))
        assertEquals(listOf("A1/N", "A2/CA", "A2/C"), report.missingAtoms)
        assertEquals(2, report.bondLengths.size)
        assertEquals(1.3, report.bondLengths.last().lengthAngstrom, 1e-12)
    }

    @Test fun screeningUsesThePublishedModelAndRangeConvention() {
        val sequence = ProteinSequence("I".repeat(19) + "D".repeat(40) + "I".repeat(19))
        val result = ProteinScreen.analyze(sequence)
        assertEquals(ProteinMLPredictor.predictMembrane(sequence).label, result.membranePrediction.label)
        assertEquals(listOf(0..27, 50..77), result.membraneCandidateRanges)
        assertEquals(38.0 / 78, result.sheetCompositionFraction, 1e-12)
    }

    @Test fun dockingChoosesContactOverOverlapAndSeparation() {
        val atom = SphereAtom(point(0.0), 1.0)
        val pose = RigidDocking.bestPose(listOf(atom), listOf(atom), listOf(point(0.0), point(10.0), point(2.0)))
        assertEquals(listOf(point(2.0)), pose.positions)
        assertEquals(-1.0, pose.shapeScore)
    }

    @Test fun poseRmsdCountsTranslationAndUsesMeanSquaredDistance() {
        val reference = listOf(point(0.0), point(2.0))
        assertEquals(0.0, PoseEvaluation.rmsd(reference, reference))
        assertEquals(3.0, PoseEvaluation.rmsd(listOf(point(3.0), point(5.0)), reference))
        assertEquals(kotlin.math.sqrt(2.0), PoseEvaluation.rmsd(listOf(point(0.0), point(4.0)), reference))
    }
}

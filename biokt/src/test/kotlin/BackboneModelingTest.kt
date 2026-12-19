package biokt.modeling

import biokt.structure.*
import kotlin.test.*

class BackboneModelingTest {
    private val a = Point3D(0.0, 1.0, 0.0)
    private val b = Point3D(0.0, 0.0, 0.0)
    private val c = Point3D(1.0, 0.0, 0.0)

    @Test fun buildsSignedTorsionsAndPreservesThemDuringIdealization() {
        for (torsion in listOf(-120.0, -35.0, 0.0, 70.0, 175.0)) {
            val d = BackboneModeling.placeAtom(a, b, c, 1.6, 108.0, torsion)
            val bond = d - c
            assertEquals(1.6, kotlin.math.sqrt(bond.dot(bond)), 1e-10)
            assertEquals(108.0, Math.toDegrees(kotlin.math.acos(-bond.x/1.6)), 1e-10)
            val chain = listOf(BackboneResidue("1",a,b,c), BackboneResidue("2",d,a,b))
            assertEquals(torsion, BackboneGeometry.analyze(chain).first().psi!!, 1e-10)
            val ideal = BackboneModeling.idealizeBondLengths(chain)
            assertEquals(a, ideal.first().n)
            assertEquals(torsion, BackboneGeometry.analyze(ideal).first().psi!!, 1e-10)
            val lengths = BackboneValidation.inspect(ideal).bondLengths.map { it.lengthAngstrom }
            listOf(1.458,1.525,1.329,1.458,1.525).zip(lengths).forEach { (target, measured) ->
                assertEquals(target, measured, 1e-10)
            }
        }
    }

    @Test fun rejectsUndefinedGeometry() {
        assertFailsWith<IllegalArgumentException> { BackboneModeling.placeAtom(b,c,c,1.0,90.0,30.0) }
        assertFailsWith<IllegalArgumentException> {
            BackboneModeling.idealizeBondLengths(listOf(BackboneResidue("1",a,null,c)))
        }
    }
}

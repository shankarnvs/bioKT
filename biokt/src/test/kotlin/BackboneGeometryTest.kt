package biokt.structure

import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertNull

class BackboneGeometryTest {
    private val a = Point3D(0.0, 1.0, 0.0)
    private val b = Point3D(0.0, 0.0, 0.0)
    private val c = Point3D(1.0, 0.0, 0.0)

    @Test fun signedAnglesAndTermini() {
        for (sign in listOf(-1.0, 1.0)) {
            val d = Point3D(1.0, 0.0, sign)
            val rows = BackboneGeometry.analyze(listOf(
                BackboneResidue("A1", a, b, c),
                BackboneResidue("A2", d, b, c)
            ))
            assertNull(rows.first().phi)
            assertEquals(sign * 90.0, rows.first().psi!!, 1e-10)
            assertEquals(0.0, rows.first().omega!!, 1e-10)
            assertEquals(0.0, rows.last().phi!!, 1e-10)
            assertNull(rows.last().psi)
            assertNull(rows.last().omega)
        }
    }

    @Test fun missingAndCollinearCoordinates() {
        val rows = BackboneGeometry.analyze(listOf(
            BackboneResidue("1", null, a, b), BackboneResidue("2", a, c, a)
        ))
        assertNull(rows.first().psi)
        assertNull(rows.first().omega)
        assertNull(rows.last().phi)
    }
}

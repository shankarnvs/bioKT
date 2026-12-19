package biokt.structure

import kotlin.math.atan2
import kotlin.math.sqrt

/** Cartesian coordinates in angstroms. */
data class Point3D(val x: Double, val y: Double, val z: Double) {
    init {
        require(x.isFinite() && y.isFinite() && z.isFinite()) { "Coordinates must be finite" }
    }

    internal operator fun minus(other: Point3D) = Point3D(x - other.x, y - other.y, z - other.z)
    internal fun dot(other: Point3D) = x * other.x + y * other.y + z * other.z
    internal fun cross(other: Point3D) =
        Point3D(y * other.z - z * other.y, z * other.x - x * other.z, x * other.y - y * other.x)
}

/** One residue in a single conformer. Preserve chain, residue number and insertion code in id. */
data class BackboneResidue(val id: String, val n: Point3D?, val ca: Point3D?, val c: Point3D?)

/** Signed degrees. Omega describes the peptide bond from this residue to the next. */
data class BackboneAngles(val residueId: String, val phi: Double?, val psi: Double?, val omega: Double?)

object BackboneGeometry {
    /** Supply one covalently continuous peptide segment per call, in N-to-C order.
     * Missing atoms, terminal angles and collinear configurations yield null for affected angles.
     */
    fun analyze(segment: List<BackboneResidue>): List<BackboneAngles> =
        segment.mapIndexed { index, residue ->
            val previous = segment.getOrNull(index - 1)
            val next = segment.getOrNull(index + 1)
            BackboneAngles(
                residue.id,
                torsion(previous?.c, residue.n, residue.ca, residue.c),
                torsion(residue.n, residue.ca, residue.c, next?.n),
                torsion(residue.ca, residue.c, next?.n, next?.ca)
            )
        }

    private fun torsion(a: Point3D?, b: Point3D?, c: Point3D?, d: Point3D?): Double? {
        if (a == null || b == null || c == null || d == null) return null
        val axis = c - b
        val first = (b - a).cross(axis)
        val second = axis.cross(d - c)
        if (first.dot(first) < 1e-20 || second.dot(second) < 1e-20) return null
        val sineTerm = first.cross(second).dot(axis) / sqrt(axis.dot(axis))
        return Math.toDegrees(atan2(sineTerm, first.dot(second)))
    }
}

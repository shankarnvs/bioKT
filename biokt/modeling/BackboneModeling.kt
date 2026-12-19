package biokt.modeling

import biokt.structure.BackboneResidue
import biokt.structure.PeptideBondReference
import biokt.structure.Point3D
import kotlin.math.cos
import kotlin.math.sin
import kotlin.math.sqrt

object BackboneModeling {
    /** Build a fourth atom from three ordered coordinates and supplied internal coordinates.
     * The angle is B-C-D. The signed torsion is A-B-C-D, in BioKt's convention.
     */
    fun placeAtom(a: Point3D, b: Point3D, c: Point3D, lengthAngstrom: Double,
                  angleDegrees: Double, torsionDegrees: Double): Point3D {
        require(lengthAngstrom.isFinite() && lengthAngstrom > 0)
        require(angleDegrees > 0 && angleDegrees < 180 && torsionDegrees.isFinite())
        val axis = unit(c - b)
        val normal = unit((b - a).cross(axis))
        val transverse = normal.cross(axis)
        val angle = Math.toRadians(angleDegrees)
        val torsion = Math.toRadians(torsionDegrees % 360)
        val along = -lengthAngstrom * cos(angle)
        val across = lengthAngstrom * sin(angle) * cos(torsion)
        val above = lengthAngstrom * sin(angle) * sin(torsion)
        return Point3D(c.x + along*axis.x + across*transverse.x + above*normal.x,
            c.y + along*axis.y + across*transverse.y + above*normal.y,
            c.z + along*axis.z + across*transverse.z + above*normal.z)
    }

    /** Idealize the bond lengths of one complete continuous N-CA-C segment in angstroms.
     * Anchors the first N and preserves each original bond direction. Displacements can
     * accumulate toward the C terminus. Generic targets apply equally to all residues.
     */
    fun idealizeBondLengths(segment: List<BackboneResidue>): List<BackboneResidue> {
        var lastInput: Point3D? = null
        var lastOutput: Point3D? = null
        fun advance(input: Point3D, target: PeptideBondReference): Point3D {
            val previous = lastInput
            val output = if (previous == null) input else {
                val direction = unit(input - previous)
                val origin = checkNotNull(lastOutput)
                Point3D(origin.x + target.mean*direction.x, origin.y + target.mean*direction.y,
                    origin.z + target.mean*direction.z)
            }
            lastInput = input
            lastOutput = output
            return output
        }
        return segment.map { residue ->
            require(residue.n != null && residue.ca != null && residue.c != null) {
                "Incomplete backbone at residue ${residue.id}"
            }
            BackboneResidue(residue.id, advance(residue.n, PeptideBondReference.C_N),
                advance(residue.ca, PeptideBondReference.N_CA), advance(residue.c, PeptideBondReference.CA_C))
        }
    }

    private fun unit(v: Point3D): Point3D {
        val length = sqrt(v.dot(v))
        require(length.isFinite() && length > 1e-10) { "Degenerate backbone geometry" }
        return Point3D(v.x/length, v.y/length, v.z/length)
    }
}

package biokt.docking

import biokt.structure.Point3D
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.sqrt

/** Coordinates and contact radii in angstroms. */
data class SphereAtom(val position: Point3D, val radius: Double) {
    init { require(radius.isFinite() && radius > 0) }
}

data class DockedPose(val positions: List<Point3D>, val shapeScore: Double)

object RigidDocking {
    /** Coarse rigid shape search over supplied ligand centers and the 24 proper cube rotations.
     * Lower scores are preferred. Model units are arbitrary. Atom order is preserved.
     */
    fun bestPose(receptor: List<SphereAtom>, ligand: List<SphereAtom>, centers: List<Point3D>): DockedPose {
        require(receptor.isNotEmpty() && ligand.isNotEmpty() && centers.isNotEmpty())
        val centroid = Point3D(ligand.map { it.position.x }.average(),
            ligand.map { it.position.y }.average(), ligand.map { it.position.z }.average())
        val offsets = ligand.map { val p = it.position - centroid; doubleArrayOf(p.x, p.y, p.z) }
        var best: DockedPose? = null
        for (center in centers) for (i in 0..2) for (j in 0..2) {
            if (i == j) continue
            val k = 3 - i - j
            val parity = if (j == (i + 1) % 3) 1 else -1
            for (sx in listOf(-1, 1)) for (sy in listOf(-1, 1)) {
                val positions = offsets.map { p ->
                    Point3D(center.x + sx*p[i], center.y + sy*p[j], center.z + sx*sy*parity*p[k])
                }
                var score = 0.0
                for ((n, p) in positions.withIndex()) for (atom in receptor) {
                    val delta = p - atom.position
                    val gap = sqrt(delta.dot(delta)) - ligand[n].radius - atom.radius
                    // Repulsion for overlapping spheres and a smooth contact preference at zero gap.
                    score += 4.0 * minOf(gap, 0.0) * minOf(gap, 0.0) - exp(-abs(gap) * 2.0)
                }
                if (best == null || score < best.shapeScore) best = DockedPose(positions, score)
            }
        }
        return checkNotNull(best)
    }
}

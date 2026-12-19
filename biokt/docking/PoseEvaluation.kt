package biokt.docking

import biokt.structure.Point3D
import kotlin.math.sqrt

object PoseEvaluation {
    /** Heavy-atom RMSD in angstroms in a common receptor coordinate frame.
     * The caller supplies matching atom order, including any symmetry-equivalent atom mapping.
     * No fitting is performed: translation and rotation errors must count in redocking.
     */
    fun rmsd(predicted: List<Point3D>, observed: List<Point3D>): Double {
        require(predicted.isNotEmpty() && predicted.size == observed.size)
        return sqrt(predicted.indices.sumOf { i ->
            val difference = predicted[i] - observed[i]
            difference.dot(difference)
        } / predicted.size)
    }
}

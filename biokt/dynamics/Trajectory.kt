package biokt.dynamics

import biokt.structure.Point3D
import kotlin.math.sqrt

object Trajectory {
    /** Equally weighted population RMSF (angstroms) about the temporal mean after each
     * frame is least-squares superposed on the reference using all supplied sites.
     * Supply unwrapped coordinates with matching atom order. Frames are consumed once.
     */
    fun alignedRmsf(reference: List<Point3D>, frames: Sequence<List<Point3D>>): List<Double> {
        require(reference.isNotEmpty())
        val target = centered(reference)
        val means = Array(reference.size) { DoubleArray(3) }
        val m2 = DoubleArray(reference.size)
        var count = 0L
        for (frame in frames) {
            require(frame.size == target.size) { "Frame size differs from reference" }
            val source = centered(frame)
            val s = Array(3) { DoubleArray(3) }
            for (i in source.indices) {
                val p = source[i]
                val q = target[i]
                val a = doubleArrayOf(p.x,p.y,p.z)
                val b = doubleArrayOf(q.x,q.y,q.z)
                for (j in 0..2) for (k in 0..2) s[j][k] += a[j]*b[k]
            }
            // Horn quaternion matrix for the proper rotation from source to target.
            val (xx,xy,xz) = s[0]; val (yx,yy,yz) = s[1]; val (zx,zy,zz) = s[2]
            val eig = SymmetricEigen(arrayOf(
                doubleArrayOf(xx+yy+zz,yz-zy,zx-xz,xy-yx),
                doubleArrayOf(yz-zy,xx-yy-zz,xy+yx,zx+xz),
                doubleArrayOf(zx-xz,xy+yx,-xx+yy-zz,yz+zy),
                doubleArrayOf(xy-yx,zx+xz,yz+zy,-xx-yy+zz)))
            val k = eig.values.indices.maxBy { eig.values[it] }
            val w = eig.vectors[0][k]
            val v = Point3D(eig.vectors[1][k],eig.vectors[2][k],eig.vectors[3][k])
            count++
            for ((i,p) in source.withIndex()) {
                val cross = v.cross(p)
                val twice = v.cross(cross)
                val xyz = doubleArrayOf(p.x+2*(w*cross.x+twice.x),
                    p.y+2*(w*cross.y+twice.y),p.z+2*(w*cross.z+twice.z))
                for (j in 0..2) {
                    val delta = xyz[j] - means[i][j]
                    means[i][j] += delta/count
                    m2[i] += delta*(xyz[j]-means[i][j])
                }
            }
        }
        require(count > 0) { "At least one frame is required" }
        return m2.map { sqrt(it.coerceAtLeast(0.0)/count) }
    }

    private fun centered(points: List<Point3D>): List<Point3D> {
        val center = Point3D(points.map { it.x }.average(),points.map { it.y }.average(),points.map { it.z }.average())
        return points.map { it - center }
    }
}

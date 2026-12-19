package biokt.dynamics

import biokt.structure.Point3D
import kotlin.math.sqrt

data class NormalMode(val eigenvalue: Double, val displacement: List<Point3D>)
data class NetworkModes(val contacts: Int, val zeroModes: Int, val modes: List<NormalMode>,
                        val relativeMeanSquareFluctuation: List<Double>)

object ElasticNetwork {
    /** Ordered C-alpha sites in angstroms, uniform masses and spring constant.
     * Includes contacts at the cutoff. Positive modes are sorted softest first.
     * Relative MSF uses all retained modes and is normalized to mean one, or zero
     * everywhere for a contact-free network. Dense solver intended for small systems.
     */
    fun analyze(sites: List<Point3D>, cutoff: Double = 15.0, spring: Double = 1.0): NetworkModes {
        require(sites.isNotEmpty() && cutoff.isFinite() && cutoff > 0 && spring.isFinite() && spring > 0)
        val n = sites.size * 3
        val h = Array(n) { DoubleArray(n) }
        var contacts = 0
        for (i in sites.indices) for (j in i+1 until sites.size) {
            val d = sites[j] - sites[i]
            val distance = sqrt(d.dot(d))
            require(distance.isFinite() && distance > 0) { "Coincident or invalid sites at $i, $j" }
            if (distance > cutoff) continue
            val u = doubleArrayOf(d.x/distance,d.y/distance,d.z/distance)
            contacts++
            for (a in 0..2) for (b in 0..2) {
                val k = u[a]*u[b]
                h[3*i+a][3*i+b] += k
                h[3*j+a][3*j+b] += k
                h[3*i+a][3*j+b] -= k
                h[3*j+a][3*i+b] -= k
            }
        }
        val eigen = SymmetricEigen(h)
        val tolerance = eigen.values.max() * 1e-10
        val msf = DoubleArray(sites.size)
        val modes = eigen.values.indices.sortedBy { eigen.values[it] }.filter { eigen.values[it] > tolerance }.map { k ->
            val v = sites.indices.map { i ->
                val p = Point3D(eigen.vectors[3*i][k],eigen.vectors[3*i+1][k],eigen.vectors[3*i+2][k])
                msf[i] += p.dot(p) / eigen.values[k]
                p
            }
            NormalMode(spring * eigen.values[k],v)
        }
        val mean = msf.average()
        return NetworkModes(contacts,n-modes.size,modes,msf.map { if (mean > 0) it/mean else 0.0 })
    }
}

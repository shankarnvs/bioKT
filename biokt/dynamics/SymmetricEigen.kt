package biokt.dynamics

import kotlin.math.*

/** Cyclic Jacobi diagonalization for the dense symmetric matrices used in this package.
 * On return eigenvectors are columns; the input matrix is consumed.
 */
internal class SymmetricEigen(matrix: Array<DoubleArray>) {
    val values: DoubleArray
    val vectors: Array<DoubleArray>
    init {
        val n = matrix.size
        vectors = Array(n) { i -> DoubleArray(n) { j -> if (i == j) 1.0 else 0.0 } }
        val scale = matrix.maxOf { row -> row.maxOf { abs(it) } }
        require(scale.isFinite()) { "Non-finite matrix; check coordinate scale" }
        val tolerance = scale * 1e-14
        var converged = false
        for (sweep in 0 until 100) {
            var changed = false
            for (p in 0 until n) for (q in p+1 until n) {
                val off = matrix[p][q]
                if (abs(off) <= tolerance) continue
                changed = true
                val tau = (matrix[q][q] - matrix[p][p]) / (2 * off)
                val t = Math.copySign(1.0, tau) / (abs(tau) + hypot(1.0, tau))
                val c = 1 / hypot(1.0,t)
                val s = c*t
                matrix[p][p] -= t*off
                matrix[q][q] += t*off
                matrix[p][q] = 0.0
                matrix[q][p] = 0.0
                for (k in 0 until n) {
                    if (k != p && k != q) {
                        val x = matrix[k][p]
                        val y = matrix[k][q]
                        matrix[k][p] = c*x - s*y
                        matrix[p][k] = matrix[k][p]
                        matrix[k][q] = s*x + c*y
                        matrix[q][k] = matrix[k][q]
                    }
                    val x = vectors[k][p]
                    val y = vectors[k][q]
                    vectors[k][p] = c*x - s*y
                    vectors[k][q] = s*x + c*y
                }
            }
            if (!changed) { converged = true; break }
        }
        check(converged) { "Symmetric eigensolver did not converge" }
        values = DoubleArray(n) { matrix[it][it] }
    }
}

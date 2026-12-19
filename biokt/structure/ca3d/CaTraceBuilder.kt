package biokt.structure.ca3d

import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.max
import kotlin.math.sqrt
import java.util.Random

/**
 * Builds a coarse C-alpha trace from per-residue secondary-structure probabilities and predicted contact numbers.
 *
 * Restraints (same as benchmarks/vaccine/structure3d/build_ca_model.py):
 *   bond     consecutive CA-CA distance 3.8 A
 *   clash    non-neighbour CA-CA distance at least 4.0 A
 *   helix    i,i+3 = 5.0 A and i,i+4 = 6.2 A, weighted by helix probabilities of both residues
 *   strand   i,i+2 = 6.6 A, weighted by strand probabilities of both residues
 *   contact  soft count of CA atoms within 10 A matched to the predicted contact number
 *
 * Optimiser: Adam on analytic gradients. The random start differs from the Python build (java.util.Random, not torch),
 * so coordinates are not identical to the Python output, but the restraints and loss are the same.
 *
 * This is a coarse trace for layout only. It is not an atomic structure.
 */
class CaTraceBuilder(
    private val helixProb: DoubleArray,   // p(helix) per residue
    private val strandProb: DoubleArray,  // p(strand) per residue
    private val contactNumber: DoubleArray,
    private val steps: Int = 3000,
    private val seeds: List<Long> = listOf(0L, 1L, 2L),
    private val learningRate: Double = 0.05,
) {
    init {
        require(helixProb.size == strandProb.size && strandProb.size == contactNumber.size) { "length mismatch" }
    }

    val n: Int get() = contactNumber.size

    data class Result(val coords: DoubleArray, val loss: Double, val seed: Long) // flat xyz, length 3n

    fun build(): Result {
        var best: Result? = null
        for (seed in seeds) {
            val r = optimise(seed)
            if (best == null || r.loss < best.loss) best = r
        }
        val b = best!!
        centre(b.coords)
        return b
    }

    private fun optimise(seed: Long): Result {
        val rnd = Random(seed)
        val x = DoubleArray(3 * n)
        // random walk with 3.8 A steps
        for (i in 1 until n) {
            var gx = rnd.nextGaussian(); var gy = rnd.nextGaussian(); var gz = rnd.nextGaussian()
            val norm = sqrt(gx * gx + gy * gy + gz * gz)
            gx = gx / norm * BOND; gy = gy / norm * BOND; gz = gz / norm * BOND
            x[3 * i] = x[3 * (i - 1)] + gx
            x[3 * i + 1] = x[3 * (i - 1) + 1] + gy
            x[3 * i + 2] = x[3 * (i - 1) + 2] + gz
        }

        val m = DoubleArray(3 * n)
        val v = DoubleArray(3 * n)
        val grad = DoubleArray(3 * n)
        var loss = 0.0
        val count = DoubleArray(n)
        val beta1 = 0.9; val beta2 = 0.999; val eps = 1e-8

        for (step in 1..steps) {
            loss = lossAndGrad(x, grad, count)
            val b1t = 1 - Math.pow(beta1, step.toDouble())
            val b2t = 1 - Math.pow(beta2, step.toDouble())
            for (k in 0 until 3 * n) {
                m[k] = beta1 * m[k] + (1 - beta1) * grad[k]
                v[k] = beta2 * v[k] + (1 - beta2) * grad[k] * grad[k]
                val mhat = m[k] / b1t
                val vhat = v[k] / b2t
                x[k] -= learningRate * mhat / (sqrt(vhat) + eps)
            }
        }
        loss = lossAndGrad(x, grad, count)
        return Result(x, loss, seed)
    }

    /** Computes the loss and fills [grad]; [count] receives the soft contact count per residue. */
    private fun lossAndGrad(x: DoubleArray, grad: DoubleArray, count: DoubleArray): Double {
        java.util.Arrays.fill(grad, 0.0)
        java.util.Arrays.fill(count, 0.0)
        var loss = 0.0

        // bond terms
        for (i in 0 until n - 1) {
            val dx = x[3 * (i + 1)] - x[3 * i]
            val dy = x[3 * (i + 1) + 1] - x[3 * i + 1]
            val dz = x[3 * (i + 1) + 2] - x[3 * i + 2]
            val d = sqrt(dx * dx + dy * dy + dz * dz).coerceAtLeast(1e-9)
            val e = d - BOND
            loss += W_BOND * e * e
            val g = 2 * W_BOND * e / d
            addPairGrad(grad, i + 1, i, g, dx, dy, dz)
        }

        // helix and strand restraints
        for (i in 0 until n) {
            if (i + 2 < n) {
                val w = strandProb[i] * strandProb[i + 2]
                if (w > 0) loss += pairRestraint(x, grad, i, i + 2, STRAND_I2, W_STRAND * w)
            }
            if (i + 3 < n) {
                val w = helixProb[i] * helixProb[i + 3]
                if (w > 0) loss += pairRestraint(x, grad, i, i + 3, HELIX_I3, W_HELIX * w)
            }
            if (i + 4 < n) {
                val w = helixProb[i] * helixProb[i + 4]
                if (w > 0) loss += pairRestraint(x, grad, i, i + 4, HELIX_I4, W_HELIX * w)
            }
        }

        // non-neighbour pairs: clash and contact count, computed in one pass over pairs with |i-j| >= 3
        // first pass: soft counts (needed before contact gradients)
        for (i in 0 until n) {
            for (j in i + 3 until n) {
                val d = dist(x, i, j)
                val s = sigmoid((CONTACT_RADIUS - d) / 0.5)
                count[i] += s
                count[j] += s
            }
        }
        // contact-number loss for every residue, including neighbours (the Python version counts all CA pairs)
        // neighbours at |i-j| 1 or 2 are added here as well, so the counts match the Python definition.
        for (i in 0 until n) {
            for (j in i + 1 until min3(n, i + 3)) {
                val d = dist(x, i, j)
                val s = sigmoid((CONTACT_RADIUS - d) / 0.5)
                count[i] += s
                count[j] += s
            }
        }
        for (i in 0 until n) {
            val e = count[i] - contactNumber[i]
            loss += W_CONTACT * e * e
        }

        // clash loss (non-neighbour pairs only)
        for (i in 0 until n) {
            for (j in i + 3 until n) {
                val d = dist(x, i, j)
                val over = CLASH - d
                if (over > 0) {
                    loss += W_CLASH * over * over
                    val g = -2 * W_CLASH * over / d
                    addPairGrad(grad, i, j, g, x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2])
                }
            }
        }

        // contact-number gradient for every pair (i, j), i < j
        for (i in 0 until n) {
            for (j in i + 1 until n) {
                val d = dist(x, i, j)
                val s = sigmoid((CONTACT_RADIUS - d) / 0.5)
                val dLdCount = 2 * W_CONTACT * ((count[i] - contactNumber[i]) + (count[j] - contactNumber[j]))
                val dLdd = dLdCount * (-2 * s * (1 - s))
                val g = dLdd / d
                addPairGrad(grad, i, j, g, x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2])
            }
        }
        return loss
    }

    private fun pairRestraint(x: DoubleArray, grad: DoubleArray, i: Int, j: Int, target: Double, weight: Double): Double {
        val dx = x[3 * i] - x[3 * j]
        val dy = x[3 * i + 1] - x[3 * j + 1]
        val dz = x[3 * i + 2] - x[3 * j + 2]
        val d = sqrt(dx * dx + dy * dy + dz * dz).coerceAtLeast(1e-9)
        val e = d - target
        val g = 2 * weight * e / d
        addPairGrad(grad, i, j, g, dx, dy, dz)
        return weight * e * e
    }

    private fun addPairGrad(grad: DoubleArray, i: Int, j: Int, g: Double, dx: Double, dy: Double, dz: Double) {
        // d(loss)/d(x_i) = g * (x_i - x_j) / ... ; here g already includes 1/d, so multiply by the difference vector
        grad[3 * i] += g * dx; grad[3 * i + 1] += g * dy; grad[3 * i + 2] += g * dz
        grad[3 * j] -= g * dx; grad[3 * j + 1] -= g * dy; grad[3 * j + 2] -= g * dz
    }

    private fun dist(x: DoubleArray, i: Int, j: Int): Double {
        val dx = x[3 * i] - x[3 * j]
        val dy = x[3 * i + 1] - x[3 * j + 1]
        val dz = x[3 * i + 2] - x[3 * j + 2]
        return sqrt(dx * dx + dy * dy + dz * dz).coerceAtLeast(1e-9)
    }

    private fun centre(x: DoubleArray) {
        var mx = 0.0; var my = 0.0; var mz = 0.0
        for (i in 0 until n) { mx += x[3 * i]; my += x[3 * i + 1]; mz += x[3 * i + 2] }
        mx /= n; my /= n; mz /= n
        for (i in 0 until n) { x[3 * i] -= mx; x[3 * i + 1] -= my; x[3 * i + 2] -= mz }
    }

    private fun sigmoid(v: Double): Double = 1.0 / (1.0 + exp(-v))
    private fun min3(a: Int, b: Int): Int = if (a < b) a else b

    companion object {
        const val BOND = 3.8
        const val CLASH = 4.0
        const val HELIX_I3 = 5.0
        const val HELIX_I4 = 6.2
        const val STRAND_I2 = 6.6
        const val CONTACT_RADIUS = 10.0
        const val W_BOND = 100.0
        const val W_CLASH = 10.0
        const val W_HELIX = 3.0
        const val W_STRAND = 3.0
        const val W_CONTACT = 0.02
    }
}

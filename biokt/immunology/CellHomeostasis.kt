package biokt.immunology

import kotlin.math.exp
import kotlin.math.expm1

/** Educational single-pool model of resting immune-cell turnover:
 * dN/dt = supply - lossRate*N. Time units must match both rates.
 * No antigen, sequence, immune-response prediction or fitted physiological parameters.
 */
class CellHomeostasis(val supply: Double, val lossRate: Double) {
    init { require(supply.isFinite() && supply >= 0 && lossRate.isFinite() && lossRate >= 0) }

    /** Exact solution at elapsed time t, including the zero-loss limit. */
    fun count(initial: Double, t: Double): Double {
        require(initial.isFinite() && initial >= 0 && t.isFinite() && t >= 0)
        val decay = lossRate*t
        if (decay == 0.0) return initial + supply*t
        return initial*exp(-decay) + supply*(-expm1(-decay)/lossRate)
    }
}

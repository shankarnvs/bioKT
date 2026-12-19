package biokt.epitope

import biokt.ProteinAnalysis
import biokt.ProteinSequence

/** A contiguous candidate region. [range] is zero-based and inclusive; [score] is the mean
 * window score across the region on the chosen propensity scale.
 */
data class EpitopeCandidate(val range: IntRange, val sequence: String, val score: Double)

/** Sliding-window B-cell epitope candidate predictor.
 *
 * Heuristic only: it scores windows on a residue propensity scale (Parker hydrophilicity by
 * default, a surface-exposure proxy) and reports runs of windows above a threshold. It is not
 * trained or validated against epitope data and must not be used as an accuracy claim.
 */
object EpitopePredictor {
    const val DEFAULT_SCALE = "Parker"
    const val DEFAULT_WINDOW = 7
    const val DEFAULT_THRESHOLD = 1.0

    /** Window-averaged scores; element i covers residues i until i+window (zero-based). */
    fun windowScores(sequence: ProteinSequence, window: Int = DEFAULT_WINDOW, scale: String = DEFAULT_SCALE): List<Double> {
        require(window >= 2 && window % 2 == 1) { "Window must be odd and at least 3" }
        if (sequence.length < window) return emptyList()
        return ProteinAnalysis(sequence).proteinScale(scale, window)
    }

    /** Merge runs of windows scoring at or above [threshold] into candidate regions. */
    fun predict(
        sequence: ProteinSequence,
        window: Int = DEFAULT_WINDOW,
        threshold: Double = DEFAULT_THRESHOLD,
        scale: String = DEFAULT_SCALE
    ): List<EpitopeCandidate> {
        require(threshold.isFinite())
        val scores = windowScores(sequence, window, scale)
        val regions = mutableListOf<EpitopeCandidate>()
        var start = -1
        for (i in 0..scores.size) {
            val above = i < scores.size && scores[i] >= threshold
            if (above && start < 0) start = i
            if (!above && start >= 0) {
                val end = i - 1 + window - 1
                val mean = scores.subList(start, i).average()
                regions += EpitopeCandidate(
                    start..end,
                    sequence.sequence.substring(start, end + 1),
                    mean
                )
                start = -1
            }
        }
        return regions
    }
}

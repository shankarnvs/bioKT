package biokt.signalpeptide

/**
 * Rule-based signal peptide predictor, after the von Heijne (1986) n-h-c description of signal peptides.
 *
 * It has no trained parameters. A protein is called to have a signal peptide when all three hold:
 *  - n-region: a K or R among the first five residues;
 *  - h-region: a 10-residue window, starting at residue 1-based position 2 to 26, with mean Kyte-Doolittle
 *    hydropathy of at least 1.6;
 *  - c-region: a cleavage position L (signal = residues 1..L, with L at least 12 residues past the window start
 *    and at most 60), where residues -1 (position L) and -3 (position L-2) are small (A, G, S, C or T), the
 *    von Heijne AXA rule. The smallest such L is used.
 *
 * This is a baseline, not SignalP. The thresholds are standard textbook values, not tuned on the test data.
 */
object SignalPeptidePredictor {
    const val N_WINDOW = 5
    const val H_LEN = 10
    const val H_MIN_KD = 1.6
    const val MAX_CLEAVAGE = 60
    private const val MIN_CLEAVAGE_AFTER_H = 12

    private val KD: Map<Char, Double> = mapOf(
        'A' to 1.8, 'C' to 2.5, 'D' to -3.5, 'E' to -3.5, 'F' to 2.8, 'G' to -0.4, 'H' to -3.2, 'I' to 4.5,
        'K' to -3.9, 'L' to 3.8, 'M' to 1.9, 'N' to -3.5, 'P' to -1.6, 'Q' to -3.5, 'R' to -4.5, 'S' to -0.8,
        'T' to -0.7, 'V' to 4.2, 'W' to -0.9, 'Y' to -1.3
    )
    private const val SMALL = "AGSCT"

    /** [hasSignal] is false with [cleavage] = 0 when no signal is called. Otherwise [cleavage] is the signal length L. */
    data class Prediction(val hasSignal: Boolean, val cleavage: Int, val hStart: Int)

    fun predict(sequence: String): Prediction {
        val seq = sequence.uppercase()
        val n = seq.length
        val none = Prediction(false, 0, 0)
        if (n < MIN_CLEAVAGE_AFTER_H + 2) return none
        if (seq.take(N_WINDOW).none { it == 'K' || it == 'R' }) return none

        // h-region: first window (0-based start 1..25) with mean hydropathy >= H_MIN_KD
        var hStart = -1
        for (s in 1..minOf(25, n - H_LEN)) {
            var sum = 0.0
            for (i in s until s + H_LEN) sum += KD[seq[i]] ?: return none
            if (sum / H_LEN >= H_MIN_KD) {
                hStart = s
                break
            }
        }
        if (hStart < 0) return none

        // c-region: smallest L with AXA motif (residues L-2 and L small), L >= hStart + 12 (1-based L)
        val lowest = hStart + MIN_CLEAVAGE_AFTER_H
        val highest = minOf(MAX_CLEAVAGE, n - 1)
        for (l in lowest..highest) {
            if (seq[l - 1] in SMALL && seq[l - 3] in SMALL) {
                return Prediction(true, l, hStart)
            }
        }
        return none
    }
}

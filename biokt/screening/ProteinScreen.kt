package biokt.screening

import biokt.FeatureExtractor
import biokt.MLPrediction
import biokt.ProteinAnalysis
import biokt.ProteinMLPredictor
import biokt.ProteinSequence

data class ProteinScreenResult(
    val membranePrediction: MLPrediction,
    val membraneCandidateRanges: List<IntRange>,
    val helixCompositionFraction: Double,
    val turnCompositionFraction: Double,
    val sheetCompositionFraction: Double
)

object ProteinScreen {
    /** Candidate ranges are zero-based, inclusive. Fractions summarize amino-acid composition. */
    fun analyze(sequence: ProteinSequence): ProteinScreenResult {
        val (helix, turn, sheet) = ProteinAnalysis(sequence).secondaryStructureFractions()
        return ProteinScreenResult(
            ProteinMLPredictor.predictMembrane(sequence),
            FeatureExtractor.membraneCandidateRegions(sequence), helix, turn, sheet
        )
    }
}

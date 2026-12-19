package biokt.solubility

import biokt.ProteinAnalysis
import biokt.ProteinSequence
import kotlin.math.abs

enum class ExpressionClass { SOLUBLE, INSOLUBLE, AT_THRESHOLD }

data class ExpressionSolubilityResult(val discriminant: Double, val margin: Double,
                                      val predictedClass: ExpressionClass)

/** Revised two-parameter Wilkinson–Harrison composition model for recombinant expression
 * in E. coli at 37 °C (US5989868A, eq. I). The signed margin is CV minus 1.71.
 * It is a classification score, with no concentration or probability units.
 */
object ExpressionSolubility {
    fun predict(protein: ProteinSequence): ExpressionSolubilityResult {
        val counts = ProteinAnalysis(protein).counts
        val length = protein.length.toDouble()
        val turnFraction = "NGPS".sumOf { counts.getValue(it) } / length
        val chargeFraction = (counts.getValue('R') + counts.getValue('K') -
                counts.getValue('D') - counts.getValue('E')) / length
        val discriminant = 15.43 * turnFraction - 29.56 * abs(chargeFraction - 0.03)
        val margin = discriminant - 1.71
        val predicted = when {
            margin < 0 -> ExpressionClass.SOLUBLE
            margin > 0 -> ExpressionClass.INSOLUBLE
            else -> ExpressionClass.AT_THRESHOLD
        }
        return ExpressionSolubilityResult(discriminant, margin, predicted)
    }
}

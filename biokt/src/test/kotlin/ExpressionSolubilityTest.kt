package biokt.solubility

import biokt.ProteinSequence
import kotlin.test.*

class ExpressionSolubilityTest {
    @Test fun independentlyCalculatedCompositionScores() {
        val balanced = ExpressionSolubility.predict(ProteinSequence("NGPSRKDEAA"))
        assertEquals(5.2852, balanced.discriminant, 1e-10)
        assertEquals(3.5752, balanced.margin, 1e-10)
        assertEquals(ExpressionClass.INSOLUBLE, balanced.predictedClass)
        val acidic = ExpressionSolubility.predict(ProteinSequence("DEAA"))
        assertEquals(-15.6668, acidic.discriminant, 1e-10)
        assertEquals(ExpressionClass.SOLUBLE, acidic.predictedClass)
        val basic = ExpressionSolubility.predict(ProteinSequence("KRAA"))
        assertEquals(-13.8932, basic.discriminant, 1e-10)
    }

    @Test fun rejectsAmbiguousOrEmptySequence() {
        for (input in listOf("", "AXXA")) assertFailsWith<IllegalArgumentException> {
            ExpressionSolubility.predict(ProteinSequence(input))
        }
    }
}

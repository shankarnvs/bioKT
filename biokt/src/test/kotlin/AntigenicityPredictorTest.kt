package biokt.antigenicity

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class AntigenicityPredictorTest {
    private data class Case(val protein: String, val sequence: String, val python: Double)

    private fun fixture(): List<Case> =
        File("src/test/resources/antigenicity_parity.tsv").readLines().drop(1).filter { it.isNotBlank() }.map {
            val f = it.split('\t')
            Case(f[0], f[1], f[2].toDouble())
        }

    /** The Python training script (benchmarks/vaccine/scripts/train_antigenicity.py) and Kotlin must agree. */
    @Test fun matchesPythonReferenceProbabilities() {
        val cases = fixture()
        assertEquals(40, cases.size)
        for (c in cases) {
            val actual = AntigenicityPredictor.probability(c.sequence)
            // Python writes probabilities to ten decimals; allow for floating-point ordering differences.
            assertTrue(abs(actual - c.python) < 1e-6, "${c.protein}: kotlin=$actual python=${c.python}")
        }
    }

    @Test fun featureVectorHasExpectedLayout() {
        val f = AntigenicityPredictor.features("MKALVLLYLLFSSAYSRGVFRRDTHKPPVYK")
        assertEquals(26, f.size)
        // Composition sums to one.
        assertEquals(1.0, f.take(20).sum(), 1e-9)
    }

    @Test fun probabilityIsBetweenZeroAndOne() {
        val p = AntigenicityPredictor.probability("MKALVLLYLLFSSAYSRGVFRRDTHKPPVYKAAAAAAGGGG")
        assertTrue(p in 0.0..1.0)
    }

    @Test fun rejectsBadInput() {
        assertFailsWith<IllegalArgumentException> { AntigenicityPredictor.probability("MKAL") }
        assertFailsWith<IllegalArgumentException> { AntigenicityPredictor.probability("MKALVLLXLLFSSAYSRGVF") }
    }
}

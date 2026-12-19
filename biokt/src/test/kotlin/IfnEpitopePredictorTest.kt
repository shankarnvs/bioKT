package biokt.immunology

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class IfnEpitopePredictorTest {
    private fun reference(): List<Pair<String, Double>> =
        File("src/test/resources/ifng_parity.tsv").readLines().drop(1).filter { it.isNotBlank() }.map {
            val f = it.split('\t')
            f[0] to f[1].toDouble()
        }

    @Test fun matchesPythonReferenceProbabilities() {
        val ref = reference()
        assertEquals(20, ref.size)
        for ((peptide, python) in ref) {
            val actual = IfnEpitopePredictor.probability(peptide)
            assertTrue(abs(actual - python) < 1e-5, "$peptide: kotlin=$actual python=$python")
        }
    }

    @Test fun featureVectorHasExpectedShapeAndSums() {
        val x = IfnEpitopePredictor.features("ACDEFGHIK")
        assertEquals(421, x.size)
        assertEquals(1.0, x.take(20).sum(), 1e-12)     // amino-acid composition
        assertEquals(1.0, x.slice(20 until 420).sum(), 1e-12) // dipeptide composition
        assertEquals(9 / 25.0, x[420], 1e-12)
    }

    @Test fun probabilityIsInUnitIntervalAndCaseInsensitive() {
        val p = IfnEpitopePredictor.probability("nlvpmvatv")
        assertTrue(p in 0.0..1.0)
        assertEquals(IfnEpitopePredictor.probability("NLVPMVATV"), p, 1e-12)
    }

    @Test fun rejectsBadInput() {
        assertFailsWith<IllegalArgumentException> { IfnEpitopePredictor.probability("A") }
        assertFailsWith<IllegalArgumentException> { IfnEpitopePredictor.probability("NLVX*ATV") }
    }
}

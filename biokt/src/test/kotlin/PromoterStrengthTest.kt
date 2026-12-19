package biokt.promoter

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class PromoterStrengthTest {
    private fun fixture(): List<Triple<PromoterStrength.Medium, String, Double>> =
        File("src/test/resources/promoter_parity.tsv").readLines().drop(1).filter { it.isNotBlank() }.map {
            val f = it.split('\t')
            Triple(PromoterStrength.Medium.valueOf(f[0].uppercase()), f[1], f[2].toDouble())
        }

    /** The Python build (promoter/build_model.py) and the Kotlin predictor must agree on held-out sequences. */
    @Test fun matchesPythonReferencePredictions() {
        val cases = fixture()
        assertEquals(50, cases.size, "expected 25 sequences per medium")
        for ((medium, seq, expected) in cases) {
            val actual = PromoterStrength.predict(seq, medium)
            assertTrue(abs(actual - expected) < 1e-9, "$medium $seq: kotlin=$actual python=$expected")
        }
    }

    @Test fun rejectsInvalidOrTooShortSequences() {
        assertFailsWith<IllegalArgumentException> { PromoterStrength.predict("ACG") }
        assertFailsWith<IllegalArgumentException> { PromoterStrength.predict("ACGN".repeat(30)) }
    }

    @Test fun flagsSequencesOutsideTrainingLength() {
        assertTrue(PromoterStrength.isWithinTrainingLength("A".repeat(110)))
        assertFalse(PromoterStrength.isWithinTrainingLength("A".repeat(60)))
    }

    @Test fun modelFilesAreOnTheClasspath() {
        for (m in PromoterStrength.Medium.entries) {
            assertNotNull(PromoterStrength::class.java.getResource(m.resource), "missing ${m.resource}")
        }
    }
}

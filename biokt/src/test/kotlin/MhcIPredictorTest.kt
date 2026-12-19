package biokt.mhc

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class MhcIPredictorTest {
    private data class Case(val allele: String, val peptide: String, val python: Double)

    private fun fixture(): List<Case> =
        File("src/test/resources/mhc_parity.tsv").readLines().drop(1).filter { it.isNotBlank() }.map {
            val f = it.split('\t')
            Case(f[0], f[1], f[2].toDouble())
        }

    @Test fun loadsTheFivePaperAlleles() {
        assertEquals(
            listOf("HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*24:02", "HLA-B*07:02"),
            MhcIPredictor.alleles
        )
    }

    /** The Python training script (benchmarks/vaccine/scripts/train_mhc1_pssm.py) and the Kotlin scorer must agree. */
    @Test fun matchesPythonReferenceScores() {
        val cases = fixture()
        assertTrue(cases.size > 100, "fixture should cover all five alleles")
        for (c in cases) {
            val actual = MhcIPredictor.score(c.allele, c.peptide)
            // Python writes weights and scores to six decimals; nine positions can accumulate about 5e-6 error.
            assertTrue(abs(actual - c.python) < 1e-4, "${c.allele} ${c.peptide}: kotlin=$actual python=${c.python}")
        }
    }

    @Test fun scoringIsCaseInsensitive() {
        assertEquals(MhcIPredictor.score("HLA-A*02:01", "NLVPMVATV"), MhcIPredictor.score("HLA-A*02:01", "nlvpmvatv"))
    }

    @Test fun rejectsBadInput() {
        assertFailsWith<IllegalArgumentException> { MhcIPredictor.score("HLA-A*02:01", "NLVPMVAT") }
        assertFailsWith<IllegalArgumentException> { MhcIPredictor.score("HLA-A*02:01", "NLVPMVATVX") }
        assertFailsWith<IllegalArgumentException> { MhcIPredictor.score("HLA-A*02:01", "NLVPMVAT*") }
        assertFailsWith<IllegalArgumentException> { MhcIPredictor.score("HLA-C*99:99", "NLVPMVATV") }
    }
}

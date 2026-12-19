package biokt.mhc

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class MhcIIPredictorTest {
    private data class Case(val allele: String, val peptide: String, val python: Double)

    private fun fixture(): List<Case> =
        File("src/test/resources/mhc2_parity.tsv").readLines().drop(1).filter { it.isNotBlank() }.map {
            val f = it.split('\t')
            Case(f[0], f[1], f[2].toDouble())
        }

    @Test fun loadsTrainedDrb1Alleles() {
        assertTrue(MhcIIPredictor.alleles.size >= 20)
        assertTrue(MhcIIPredictor.alleles.all { it.startsWith("HLA-DRB1*") })
    }

    /** The Python script (benchmarks/vaccine/scripts/train_mhc2_pssm.py) and the Kotlin scorer must agree. */
    @Test fun matchesPythonReferenceScores() {
        val cases = fixture()
        assertTrue(cases.size > 100, "fixture should cover several alleles")
        for (c in cases) {
            val actual = MhcIIPredictor.score(c.allele, c.peptide)
            assertTrue(abs(actual - c.python) < 1e-4, "${c.allele} ${c.peptide}: kotlin=$actual python=${c.python}")
        }
    }

    @Test fun peptideScoreIsMaximumOverNineMers() {
        val allele = "HLA-DRB1*01:01"
        val long = "PHHTALRQAILCWGELMTLA"
        val best = (0..long.length - 9).maxOf { MhcIIPredictor.score(allele, long.substring(it, it + 9)) }
        assertEquals(best, MhcIIPredictor.score(allele, long), 1e-12)
    }

    @Test fun scoringIsCaseInsensitive() {
        assertEquals(
            MhcIIPredictor.score("HLA-DRB1*01:01", "PHHTALRQAILCWGELMTLA"),
            MhcIIPredictor.score("HLA-DRB1*01:01", "phhtalrqailcwgelmtla"),
            1e-12)
    }

    @Test fun rejectsBadInput() {
        assertFailsWith<IllegalArgumentException> { MhcIIPredictor.score("HLA-DRB1*01:01", "PHHTALRQ") }
        assertFailsWith<IllegalArgumentException> { MhcIIPredictor.score("HLA-DRB1*01:01", "PHHTALRQA*") }
        assertFailsWith<IllegalArgumentException> { MhcIIPredictor.score("HLA-DRB1*99:99", "PHHTALRQAILCWGELMTLA") }
    }
}

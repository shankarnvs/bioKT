package biokt.structure

import java.io.File
import kotlin.math.abs
import kotlin.test.*

class SecondaryStructurePredictorTest {
    private val sequence: String by lazy {
        File("src/test/resources/ss_parity_sequence.txt").readText().trim()
    }

    /** Python reference output (train_ss.py) for the first 60 residues of the same sequence. */
    private fun reference(): List<Triple<Double, Double, Double>> =
        File("src/test/resources/ss_parity.tsv").readLines()
            .filter { it.isNotBlank() && !it.startsWith("#") && !it.startsWith("index") }
            .map {
                val f = it.split('\t')
                Triple(f[1].toDouble(), f[2].toDouble(), f[3].toDouble())
            }

    @Test fun matchesPythonReferenceProbabilities() {
        val ref = reference()
        assertEquals(60, ref.size)
        val actual = SecondaryStructurePredictor.probabilities(sequence).take(60)
        for ((i, p) in actual.withIndex()) {
            val (c, e, h) = ref[i]
            assertTrue(abs(p[0] - c) < 1e-5 && abs(p[1] - e) < 1e-5 && abs(p[2] - h) < 1e-5,
                "residue $i: kotlin=${p.toList()} python=($c, $e, $h)")
        }
    }

    @Test fun probabilitiesSumToOne() {
        for (p in SecondaryStructurePredictor.probabilities(sequence)) {
            assertEquals(1.0, p.sum(), 1e-9)
        }
    }

    @Test fun predictionHasOneStatePerResidue() {
        val states = SecondaryStructurePredictor.predict(sequence)
        assertEquals(sequence.length, states.length)
        assertTrue(states.all { it in SecondaryStructurePredictor.STATES })
    }

    @Test fun rejectsEmptyAndNonLetterInput() {
        assertFailsWith<IllegalArgumentException> { SecondaryStructurePredictor.predict("") }
        assertFailsWith<IllegalArgumentException> { SecondaryStructurePredictor.predict("MKT*LL") }
    }

    @Test fun unknownResiduesDoNotThrow() {
        val states = SecondaryStructurePredictor.predict("MKXTZBLL")
        assertEquals(8, states.length)
    }
}

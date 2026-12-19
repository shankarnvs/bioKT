package biokt.structure

import java.io.File
import kotlin.math.abs
import kotlin.test.*
import org.junit.jupiter.api.Assumptions

/** The Kotlin ESM-2 encoder and sequence-to-structure head must reproduce the Python (PyTorch) outputs.
 *
 * Fixtures are written by benchmarks/vaccine/scripts/export_esm_to_biokt.py for one 40-residue test protein.
 */
class Esm2Seq2StructTest {
    private data class HeadRow(val aa: Char, val pCoil: Float, val pHelix: Float, val pStrand: Float, val contact: Float)

    /** The weights and the 151 KB embedding fixture are not in the public repository (see docs/data-and-weights.md).
     *  When they are missing the tests are skipped with this message, not failed. */
    private fun requireArtifacts() {
        val haveWeights = Esm2Encoder::class.java.getResource(Esm2Encoder.WEIGHTS_RESOURCE) != null &&
            Seq2StructNetwork::class.java.getResource(Seq2StructNetwork.WEIGHTS_RESOURCE) != null
        val haveFixture = File("src/test/resources/esm_embedding_parity.tsv").exists()
        Assumptions.assumeTrue(haveWeights && haveFixture,
            "Skipped: ESM-2 / seq2struct weights or esm_embedding_parity.tsv are not in this checkout (docs/data-and-weights.md)")
    }

    private val headLines: List<String> by lazy {
        File("src/test/resources/seq2struct_parity.tsv").readLines().filter { it.isNotBlank() }
    }

    private val sequence: String by lazy { headLines.first().removePrefix("# sequence=") }

    private fun embeddingFixture(): Array<FloatArray> =
        File("src/test/resources/esm_embedding_parity.tsv").readLines().filter { it.isNotBlank() }
            .map { line -> line.split('\t').map { it.toFloat() }.toFloatArray() }
            .toTypedArray()

    private fun headFixture(): List<HeadRow> = headLines.drop(2).map { line ->
        val f = line.split('\t')
        HeadRow(f[1][0], f[2].toFloat(), f[3].toFloat(), f[4].toFloat(), f[5].toFloat())
    }

    private val encoder: Esm2Encoder by lazy { Esm2Encoder.load() }
    private val head: Seq2StructNetwork by lazy { Seq2StructNetwork.load() }

    @Test fun archivesHoldTheExportedTensors() {
        requireArtifacts()
        val esm = TensorArchive.resource(Esm2Encoder.WEIGHTS_RESOURCE)
        assertTrue("encoder.layer.5.output.dense.weight" in esm.names)
        assertTrue(esm["embeddings.word_embeddings.weight"].shape.contentEquals(intArrayOf(33, 320)))
        val seq2struct = TensorArchive.resource(Seq2StructNetwork.WEIGHTS_RESOURCE)
        assertTrue(seq2struct["lstm.weight_ih_l0_reverse"].shape.contentEquals(intArrayOf(512, 128)))
    }

    @Test fun encoderMatchesHuggingFaceEmbeddings() {
        requireArtifacts()
        val expected = embeddingFixture()
        val actual = encoder.embed(sequence)
        assertEquals(expected.size, actual.size, "residue count")
        var maxDiff = 0f
        for (i in expected.indices) {
            assertEquals(Esm2Encoder.HIDDEN, actual[i].size)
            for (j in expected[i].indices) maxDiff = maxOf(maxDiff, abs(expected[i][j] - actual[i][j]))
        }
        println("ESM-2 encoder max abs difference vs PyTorch: $maxDiff")
        assertTrue(maxDiff < 1e-3f, "max abs difference $maxDiff")
    }

    @Test fun headMatchesPyTorchOnTheReferenceEmbedding() {
        requireArtifacts()
        val rows = headFixture()
        val out = head.predict(embeddingFixture())
        assertEquals(rows.size, out.probabilities.size)
        var maxDiff = 0f
        for (i in rows.indices) {
            val p = out.probabilities[i]
            maxDiff = maxOf(maxDiff, abs(p[0] - rows[i].pCoil), abs(p[1] - rows[i].pHelix), abs(p[2] - rows[i].pStrand))
            maxDiff = maxOf(maxDiff, abs(out.contactNumber[i] - rows[i].contact))
        }
        println("Seq2Struct head max abs difference vs PyTorch: $maxDiff")
        assertTrue(maxDiff < 1e-3f, "max abs difference $maxDiff")
    }

    @Test fun endToEndMatchesPyTorch() {
        requireArtifacts()
        val rows = headFixture()
        val out = head.predict(sequence, encoder)
        var maxDiff = 0f
        for (i in rows.indices) {
            val p = out.probabilities[i]
            maxDiff = maxOf(maxDiff, abs(p[0] - rows[i].pCoil), abs(p[1] - rows[i].pHelix), abs(p[2] - rows[i].pStrand))
            maxDiff = maxOf(maxDiff, abs(out.contactNumber[i] - rows[i].contact))
        }
        println("End-to-end max abs difference vs PyTorch: $maxDiff")
        assertTrue(maxDiff < 2e-3f, "max abs difference $maxDiff")
    }

    @Test fun probabilitiesSumToOneAndSecondaryStructureUsesCHE() {
        requireArtifacts()
        val out = head.predict(sequence, encoder)
        for (p in out.probabilities) assertTrue(abs(p.sum() - 1f) < 1e-4f)
        val ss = out.secondaryStructure()
        assertEquals(sequence.length, ss.length)
        assertTrue(ss.all { it == 'C' || it == 'H' || it == 'E' })
    }

    @Test fun rejectsBadInput() {
        requireArtifacts()
        assertFailsWith<IllegalArgumentException> { encoder.embed("") }
        assertFailsWith<IllegalArgumentException> { encoder.embed("A".repeat(Esm2Encoder.MAX_RESIDUES + 1)) }
        assertFailsWith<IllegalArgumentException> { encoder.embed("AC1") }
        assertFailsWith<IllegalArgumentException> { head.predict(arrayOf(FloatArray(10))) }
        assertFailsWith<IllegalArgumentException> { TensorArchive.fromBytes("NOPE0000".toByteArray()) }
    }

    @Test fun unknownLettersMapToUnkAndLowerCaseIsAccepted() {
        requireArtifacts()
        assertContentEquals(encoder.embed("MVRK")[0], encoder.embed("mvrk")[0])
        val unknown = encoder.embed("MJRK")  // J is not in the ESM vocabulary, so it becomes <unk>
        assertEquals(4, unknown.size)
    }
}

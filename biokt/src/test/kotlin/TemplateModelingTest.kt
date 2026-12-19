package biokt.modeling

import biokt.structure.PdbStructure
import java.io.File
import kotlin.math.sqrt
import kotlin.test.*

class TemplateModelingTest {
    private val fixtures = File("src/test/resources")
    private val crambin: Template by lazy {
        TemplateLibrary.load(fixtures).templates.single { it.id == "1CRN" }
    }

    @Test fun residueCodesRoundTrip() {
        assertEquals('M', ResidueCodes.toOneLetter("MSE"))
        assertEquals('W', ResidueCodes.toOneLetter("trp"))
        assertEquals('X', ResidueCodes.toOneLetter("XYZ"))
        assertEquals("ALA", ResidueCodes.toThreeLetter('A'))
        assertEquals("MET", ResidueCodes.toThreeLetter('M'))
        assertEquals("UNK", ResidueCodes.toThreeLetter('X'))
    }

    @Test fun blosumTablePopulated() {
        // Self-scores in BLOSUM62 are positive; a missing table would make every score -1.
        val s = TemplateModeling.align("WWWW", "WWWW")
        assertEquals(44, s.first) // 4 x W-W (11)
    }

    @Test fun pointMutantGivesExpectedIdentityAndFullCoverage() {
        val seq = crambin.sequence
        val pos = 9
        val replacement = if (seq[pos] == 'A') 'G' else 'A'
        val query = seq.substring(0, pos) + replacement + seq.substring(pos + 1)
        val hit = TemplateModeling.search(query, TemplateLibrary(listOf(crambin), emptyList())).single()
        assertEquals(seq.length, hit.pairs.size)
        assertEquals((seq.length - 1).toDouble() / seq.length, hit.identity, 1e-12)
        assertEquals(1.0, hit.coverage, 1e-12)
        assertEquals(Reliability.USABLE, Reliability.of(hit.identity))
        assertTrue(TemplateModeling.unmodelled(hit).isEmpty())
    }

    @Test fun unalignedFlanksAreReportedAsUnmodelled() {
        val seq = crambin.sequence
        val query = "GGGGG" + seq + "GGGGG"
        val hit = TemplateModeling.search(query, TemplateLibrary(listOf(crambin), emptyList())).single()
        assertEquals(seq.length, hit.pairs.size)
        assertEquals(1.0, hit.identity, 1e-12)
        assertEquals(listOf("1-5", "52-56"), TemplateModeling.toRanges(TemplateModeling.unmodelled(hit)))
    }

    @Test fun modelCopiesTemplateBackboneAndRoundTrips() {
        val seq = crambin.sequence
        val query = "GG" + seq
        val hit = TemplateModeling.search(query, TemplateLibrary(listOf(crambin), emptyList())).single()
        val out = File.createTempFile("tmodel", ".pdb")
        try {
            TemplateModeling.writeModel(query, hit, out)
            val model = PdbStructure.read(out)
            val chain = model.chains.single()
            val residues = model.chain(chain)
            assertEquals(hit.pairs.size, residues.size)
            // Each model residue's CA must sit exactly where the template residue's CA sits.
            for ((k, pair) in hit.pairs.withIndex()) {
                val (_, t) = pair
                val modelCa = residues[k].atom("CA")!!
                val templateCa = crambin.residues[t].atom("CA")!!
                val d = sqrt(
                    (modelCa.x - templateCa.x).let { it * it } +
                    (modelCa.y - templateCa.y).let { it * it } +
                    (modelCa.z - templateCa.z).let { it * it })
                assertTrue(d < 2e-3, "CA mismatch at aligned pair $k: $d A")
            }
            // Residue numbers follow the query, not the template.
            assertEquals(3, residues.first().resSeq)
            assertEquals(ResidueCodes.toThreeLetter(query[2]), residues.first { it.resSeq == 3 }.resName)
        } finally {
            out.delete()
        }
    }

    @Test fun reliabilityTiers() {
        assertEquals(Reliability.UNRELIABLE, Reliability.of(0.29))
        assertEquals(Reliability.CAUTION, Reliability.of(0.30))
        assertEquals(Reliability.CAUTION, Reliability.of(0.39))
        assertEquals(Reliability.USABLE, Reliability.of(0.40))
    }

    @Test fun rangesCollapseConsecutiveIndices() {
        assertEquals(listOf("1-3", "5", "7-8"), TemplateModeling.toRanges(listOf(0, 1, 2, 4, 6, 7)))
        assertEquals(emptyList(), TemplateModeling.toRanges(emptyList()))
    }

    @Test fun fastaReaderTakesFirstRecord() {
        val f = File.createTempFile("query", ".fasta")
        try {
            f.writeText(">sp|Q50206|ESXA_MYCLE some name\nMIQA WHFP\nALQG\n>other\nWWWW\n")
            val (id, seq) = readFastaFirst(f)
            assertEquals("sp|Q50206|ESXA_MYCLE", id)
            assertEquals("MIQAWHFPALQG", seq)
        } finally {
            f.delete()
        }
    }
}

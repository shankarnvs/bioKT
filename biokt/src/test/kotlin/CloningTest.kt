package biokt.cloning

import biokt.ProteinSequence
import biokt.RestrictionEnzymes
import kotlin.test.*

class CloningTest {
    private val human = CodonUsage.HUMAN

    private fun allCodons() = "ACGT".flatMap { a -> "ACGT".flatMap { b -> "ACGT".map { c -> "$a$b$c" } } }

    @Test fun humanTableHasAllCodonsAndKazusaValues() {
        assertEquals(1.6, human.frequency("TGA"))
        assertEquals(39.6, human.frequency("CTG"))
        assertEquals(listOf("CTG", "CTC", "CTT", "TTG", "TTA", "CTA"), human.synonyms('L'))
        assertEquals("TGA", human.synonyms('*').first())
        assertEquals(40662582L, human.codonCount)
    }

    @Test fun yeastAndSmallEcoliTablesParseAndSumToAboutOneThousand() {
        for (table in listOf(CodonUsage.YEAST, CodonUsage.ECOLI_K12_SMALL_SAMPLE, human)) {
            val total = allCodons().sumOf { table.frequency(it) }
            assertEquals(1000.0, total, 3.0, "${table.name} frequencies should sum to about 1000")
        }
        assertEquals(6534504L, CodonUsage.YEAST.codonCount)
        assertEquals(5122L, CodonUsage.ECOLI_K12_SMALL_SAMPLE.codonCount)
    }

    @Test fun smallSampleTableIsFlaggedDuringOptimization() {
        val cds = CodonOptimizer.optimize(ProteinSequence("MKL"), CodonUsage.ECOLI_K12_SMALL_SAMPLE)
        assertTrue(cds.warnings.any { "unreliable" in it }, "expected a reliability warning, got ${cds.warnings}")
        assertTrue(CodonOptimizer.optimize(ProteinSequence("MKL"), CodonUsage.YEAST).warnings.isEmpty())
    }

    @Test fun optimizerChoosesMostFrequentCodonsAndStop() {
        val cds = CodonOptimizer.optimize(ProteinSequence("MKL"), human)
        assertEquals("ATGAAGCTGTGA", cds.dna)
        assertEquals(1.0, cds.cai, 1e-12)
        assertTrue(cds.warnings.isEmpty())
    }

    @Test fun avoidsSitesAcrossCodonBoundaries() {
        // CTG is forbidden. CTC|TGA would create CTG across the boundary, so the stop becomes TAA.
        val cds = CodonOptimizer.optimize(ProteinSequence("MKL"), human, avoidSequences = listOf("CTG"))
        assertEquals("ATGAAGCTCTAA", cds.dna)
        assertFalse("CTG" in cds.dna)
        assertFalse("CAG" in cds.dna)
    }

    @Test fun failsWhenNoSynonymCanAvoidSite() {
        assertFailsWith<IllegalStateException> {
            CodonOptimizer.optimize(ProteinSequence("K"), human, avoidSequences = listOf("AAA", "AAG"))
        }
    }

    @Test fun caiDropsWhenNonPreferredCodonsAreUsed() {
        assertEquals(1.0, CodonOptimizer.cai("CTGCTG", human, includeStop = false), 1e-12)
        assertTrue(CodonOptimizer.cai("TTACTA", human, includeStop = false) < 0.5)
    }

    @Test fun rejectsNonStandardProtein() {
        assertFailsWith<IllegalArgumentException> { CodonOptimizer.optimize(ProteinSequence("MXK"), human) }
    }

    @Test fun parsesUserSuppliedTableAndRejectsMismatches() {
        val lines = human.synonyms('A').joinToString("\n") { "$it A ${human.frequency(it)}" }
        // Only 4 codons, so the 64-codon requirement must reject it.
        assertFailsWith<IllegalArgumentException> { CodonUsage.parse("partial", "test", 1L, lines) }
        assertFailsWith<IllegalArgumentException> { CodonUsage.parse("bad", "test", 1L, "GCT G 10.0") }
    }

    @Test fun geometryRecognitionsMatchTheRestrictionTable() {
        for (g in EnzymeGeometry.ALL.values) {
            assertTrue(
                RestrictionEnzymes.ENZYMES.entries.any { it.key == g.recognition && it.value.first == g.name },
                "${g.name} recognition ${g.recognition} missing from RestrictionEnzymes"
            )
        }
    }

    @Test fun overhangsFollowPublishedCutGeometry() {
        assertEquals("AATT", EnzymeGeometry.get("EcoRI").let { v -> "GAATTC".substring(v.overhangLow, v.overhangHigh) })
        assertEquals("GTAC", EnzymeGeometry.get("KpnI").let { v -> "GGTACC".substring(v.overhangLow, v.overhangHigh) })
        assertEquals(0, EnzymeGeometry.get("SmaI").let { it.overhangHigh - it.overhangLow })
    }

    @Test fun planPlacesCdsBetweenUniqueSitesAndLigatesWithMatchingOverhangs() {
        val vector = "GGGG" + "GAATTC" + "CCCC" + "CTCGAG" + "TTTT"
        val plan = CloningPlanner.plan(ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI")
        assertEquals(4, plan.fivePrimeSite)
        assertEquals(14, plan.threePrimeSite)
        assertEquals("GCGC" + "GAATTC" + "ATGAAGCTGTGA" + "CTCGAG" + "GCGC", plan.insert)
        assertEquals("AATT", plan.overhang5)
        assertEquals("TCGA", plan.overhang3)
        // Ligation regenerates both junction sites; the CDS sits at cdsStart.
        assertEquals("GGGGGAATTCATGAAGCTGTGACTCGAGTTTT", plan.construct)
        assertEquals(10, plan.cdsStart)
        assertEquals("ATGAAGCTGTGA", plan.construct.substring(plan.cdsStart, plan.cdsStart + plan.cds.dna.length))
    }

    @Test fun compatibleOverhangsFromDifferentEnzymesLigate() {
        // BamHI (GGATCC) insert into a BglII (AGATCT) vector site: both leave GATC 5′ overhangs.
        val vector = "GGGG" + "AGATCT" + "CCCC" + "CTCGAG" + "TTTT"
        val plan = CloningPlanner.plan(
            ProteinSequence("MKL"), human, vector, "BglII", "XhoI",
            CloningOptions(insertFivePrimeEnzyme = "BamHI")
        )
        assertEquals("BamHI", plan.insertFivePrimeEnzyme)
        assertEquals("GATC", plan.overhang5)
        assertTrue(plan.construct.startsWith("GGGGAGATCC"))
    }

    @Test fun rejectsOverhangMismatchBetweenDifferentEnzymes() {
        val vector = "GGGG" + "GAATTC" + "CCCC" + "CTCGAG" + "TTTT"
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(
                ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI",
                CloningOptions(insertFivePrimeEnzyme = "BglII")   // GATC overhang vs EcoRI's AATT
            )
        }
    }

    @Test fun rejectsOverhangTypeMismatch() {
        // KpnI leaves a 3′ overhang; EcoRI leaves a 5′ overhang. These cannot ligate.
        val vector = "GGGG" + "GGTACC" + "CCCC" + "CTCGAG" + "TTTT"
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(
                ProteinSequence("MKL"), human, vector, "KpnI", "XhoI",
                CloningOptions(insertFivePrimeEnzyme = "EcoRI")
            )
        }
    }

    @Test fun kozakLeaderSitsBetweenSiteAndStartCodon() {
        val vector = "GGGG" + "GAATTC" + "CCCC" + "CTCGAG" + "TTTT"
        val plan = CloningPlanner.plan(
            ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI",
            CloningOptions(leader = RibosomeLeader.KOZAK)
        )
        assertTrue(plan.insert.contains("GAATTCGCCACCATGAAG"))
        assertEquals(16, plan.cdsStart)
        assertEquals("ATGAAGCTGTGA", plan.construct.substring(plan.cdsStart, plan.cdsStart + 12))
    }

    @Test fun fusionKeepsReadingFrameWithUpstreamVectorOrf() {
        // ATG at 0 and the 5′ site at 6: the CDS starts at 12, in frame with the vector ORF.
        val vector = "ATGGGG" + "GAATTC" + "CTCGAG" + "TTTT"
        val plan = CloningPlanner.plan(
            ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI",
            CloningOptions(fusionOrfStart = 0)
        )
        assertEquals(12, plan.cdsStart)
    }

    @Test fun fusionRejectsOutOfFrameVectorOrf() {
        val vector = "AATGGG" + "GAATTC" + "CTCGAG" + "TTTT"   // ATG at 1: CDS is 2 bases out of frame
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI", CloningOptions(fusionOrfStart = 1))
        }
    }

    @Test fun fusionRejectsInFrameStopBetweenOrfAndCds() {
        val vector = "ATGTAAGGG" + "GAATTC" + "CTCGAG" + "TTTT"   // in-frame TAA at 3
        assertFailsWith<IllegalStateException> {
            CloningPlanner.plan(ProteinSequence("MKL"), human, vector, "EcoRI", "XhoI", CloningOptions(fusionOrfStart = 0))
        }
    }

    @Test fun rejectsVectorWithNonUniqueSite() {
        val vector = "GAATTC" + "GAATTC" + "CTCGAG"
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(ProteinSequence("MK"), human, vector, "EcoRI", "XhoI")
        }
    }

    @Test fun rejectsReversedSiteOrder() {
        val vector = "CTCGAG" + "GAATTC"
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(ProteinSequence("MK"), human, vector, "EcoRI", "XhoI")
        }
    }

    @Test fun rejectsUnknownEnzymeAndSameEnzymeTwice() {
        assertFailsWith<IllegalArgumentException> { EnzymeGeometry.get("NoSuchEnzyme") }
        assertFailsWith<IllegalArgumentException> {
            CloningPlanner.plan(ProteinSequence("MK"), human, "GAATTC", "EcoRI", "EcoRI")
        }
    }
}

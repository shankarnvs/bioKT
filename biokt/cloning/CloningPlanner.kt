package biokt.cloning

import biokt.CodonTables
import biokt.ProteinSequence

/** Ribosome-binding leader placed between the 5′ cloning site and the start codon. */
enum class RibosomeLeader(val sequence: String) {
    /** No leader: the CDS follows the 5′ site directly. */
    NONE(""),
    /** Eukaryotic Kozak consensus GCCACC immediately before ATG. */
    KOZAK("GCCACC"),
    /** Bacterial Shine–Dalgarno AGGAGG, then a 5-nt spacer, then ATG. */
    SHINE_DALGARNO("AGGAGGAAAAT")
}

data class CloningOptions(
    val includeStop: Boolean = true,
    /** Bases added outside each restriction site so enzymes can cut near the insert ends. */
    val endPadding: String = "GCGC",
    val leader: RibosomeLeader = RibosomeLeader.NONE,
    /** Zero-based position of an ATG in the vector upstream of the cloning site. When set, the CDS must be
     * in frame with it and must not hit an in-frame stop codon on the way (N-terminal fusion). */
    val fusionOrfStart: Int? = null,
    /** Enzymes used to cut the insert ends. Null means the same as the vector's enzyme on that end. Setting
     * different enzymes allows compatible-overhang cloning (e.g. BamHI insert into a BglII vector site). */
    val insertFivePrimeEnzyme: String? = null,
    val insertThreePrimeEnzyme: String? = null
)

/** A directional cloning design.
 * [construct] is the vector top strand after cutting, ligating the insert, and removing the MCS between the sites.
 * [cdsStart] is the zero-based position of the first CDS base in [construct]; the CDS is `construct[cdsStart, cdsStart + cds.dna.length)`.
 * [overhang5]/[overhang3] are the single-stranded top-strand sequences at each junction; both sides must match
 * for ligation.
 */
data class CloningPlan(
    val fivePrimeEnzyme: String,
    val threePrimeEnzyme: String,
    val insertFivePrimeEnzyme: String,
    val insertThreePrimeEnzyme: String,
    val fivePrimeSite: Int,
    val threePrimeSite: Int,
    val insert: String,
    val cds: OptimizedCds,
    val construct: String,
    val cdsStart: Int,
    val overhang5: String,
    val overhang3: String,
    val warnings: List<String>
)

/** Cloning simulation with explicit cut geometry.
 *
 * Modelled: unique cut sites; top- and bottom-strand cut positions giving 5′/3′ overhangs; ligation only where
 * the overhangs are the same type (5′ or 3′) and identical in sequence; regeneration of junction sites; codon
 * optimization avoiding all cloning sites; Kozak or Shine–Dalgarno leaders; end padding; in-frame fusion to an
 * upstream vector ORF with an in-frame stop-codon check.
 *
 * Not modelled (no reliable data in this repository): ligation and transformation efficiency, PCR or sequencing
 * errors, promoter activity, and whether the vector ORF is actually expressed. These must be confirmed experimentally.
 */
object CloningPlanner {

    fun plan(
        protein: ProteinSequence,
        usage: CodonUsage,
        vector: String,
        fivePrimeEnzyme: String,
        threePrimeEnzyme: String,
        options: CloningOptions = CloningOptions()
    ): CloningPlan {
        require(fivePrimeEnzyme != threePrimeEnzyme) { "Use two different enzymes for directional cloning" }
        require(options.endPadding.all { it in "ACGT" }) { "Padding must be ACGT" }
        val v = vector.uppercase()
        require(v.isNotEmpty() && v.all { it in "ACGT" }) { "Vector must be a non-empty ACGT sequence" }
        val g5 = EnzymeGeometry.get(fivePrimeEnzyme)
        val g3 = EnzymeGeometry.get(threePrimeEnzyme)
        val p5 = uniqueSite(v, g5.recognition, fivePrimeEnzyme)
        val p3 = uniqueSite(v, g3.recognition, threePrimeEnzyme)
        require(p5 + g5.recognition.length <= p3) { "$fivePrimeEnzyme site must lie upstream of $threePrimeEnzyme site" }

        val i5 = EnzymeGeometry.get(options.insertFivePrimeEnzyme ?: fivePrimeEnzyme)
        val i3 = EnzymeGeometry.get(options.insertThreePrimeEnzyme ?: threePrimeEnzyme)
        requireCompatibleType(g5, i5, "5′")
        requireCompatibleType(g3, i3, "3′")

        val avoid = listOf(g5.recognition, g3.recognition, i5.recognition, i3.recognition).distinct()
        val cds = CodonOptimizer.optimize(protein, usage, avoidSequences = avoid, includeStop = options.includeStop)

        // Insert top strand: padding, 5′ site, leader, CDS, 3′ site, padding.
        val s5 = options.endPadding.length
        val cdsInInsert = s5 + i5.recognition.length + options.leader.sequence.length
        val s3 = cdsInInsert + cds.dna.length
        val insert = options.endPadding + i5.recognition + options.leader.sequence + cds.dna + i3.recognition + options.endPadding

        // Ligation: the single-stranded region of each insert end must equal the vector's region at the same junction.
        val insertOverhang5 = insert.substring(s5 + i5.overhangLow, s5 + i5.overhangHigh)
        val vectorOverhang5 = v.substring(p5 + g5.overhangLow, p5 + g5.overhangHigh)
        require(insertOverhang5 == vectorOverhang5) {
            "5′ overhang mismatch: insert '$insertOverhang5' (${i5.name}) vs vector '$vectorOverhang5' (${g5.name})"
        }
        val insertOverhang3 = insert.substring(s3 + i3.overhangLow, s3 + i3.overhangHigh)
        val vectorOverhang3 = v.substring(p3 + g3.overhangLow, p3 + g3.overhangHigh)
        require(insertOverhang3 == vectorOverhang3) {
            "3′ overhang mismatch: insert '$insertOverhang3' (${i3.name}) vs vector '$vectorOverhang3' (${g3.name})"
        }

        // Ligated top strand: vector up to its 5′ cut, insert between its own cuts, vector from its 3′ cut.
        val insertFragment = insert.substring(s5 + i5.topCut, s3 + i3.topCut)
        val construct = v.substring(0, p5 + g5.topCut) + insertFragment + v.substring(p3 + g3.topCut)
        val cdsStart = p5 + g5.topCut + (cdsInInsert - (s5 + i5.topCut))

        verify(protein, cds.dna, options.includeStop, construct, cdsStart, listOf(g5.recognition, g3.recognition))
        checkFusion(v, construct, cdsStart, p5, options.fusionOrfStart)

        return CloningPlan(
            fivePrimeEnzyme, threePrimeEnzyme, i5.name, i3.name, p5, p3, insert, cds, construct, cdsStart,
            insertOverhang5, insertOverhang3, cds.warnings
        )
    }

    /** Ends can only ligate if both are 5′ overhangs, both are 3′ overhangs, or both are blunt. */
    private fun requireCompatibleType(vectorEnd: EnzymeGeometry, insertEnd: EnzymeGeometry, end: String) {
        fun type(g: EnzymeGeometry) = (g.bottomCut - g.topCut).compareTo(0)
        require(type(vectorEnd) == type(insertEnd)) {
            "$end ends incompatible: ${vectorEnd.name} and ${insertEnd.name} give different overhang types"
        }
    }

    private fun uniqueSite(vector: String, site: String, enzyme: String): Int {
        val hits = occurrences(vector, site)
        require(hits.size == 1) { "$enzyme site must occur exactly once in the vector (found ${hits.size})" }
        return hits.single()
    }

    private fun verify(
        protein: ProteinSequence, cdsDna: String, includeStop: Boolean,
        construct: String, cdsStart: Int, sites: List<String>
    ) {
        require(cdsDna.length % 3 == 0) { "CDS length is not a multiple of 3" }
        val translated = cdsDna.chunked(3).map { CodonTables.STANDARD.translate(it) }
        val body = if (includeStop) translated.dropLast(1) else translated
        check(body.none { it == '*' }) { "Internal stop codon in CDS" }
        check(body.joinToString("") == protein.sequence.trimEnd('*')) { "CDS does not translate back to the input protein" }
        if (includeStop) check(translated.last() == '*') { "CDS does not end in a stop codon" }
        check(construct.substring(cdsStart, cdsStart + cdsDna.length) == cdsDna) { "CDS is not at the expected position in the construct" }
        // No cloning site may occur inside the CDS, including across codon boundaries.
        val cds = construct.substring(cdsStart, cdsStart + cdsDna.length)
        for (site in sites) {
            check(occurrences(cds, site).isEmpty()) { "Cloning site $site occurs inside the CDS" }
        }
    }

    /** N-terminal fusion check: the CDS must be in frame with the vector ORF and no in-frame stop may lie between. */
    private fun checkFusion(vector: String, construct: String, cdsStart: Int, p5: Int, orfStart: Int?) {
        if (orfStart == null) return
        require(orfStart in 0 until p5) { "Fusion ORF start must lie upstream of the 5′ site" }
        require(vector.substring(orfStart, orfStart + 3) == "ATG") { "No ATG at fusion ORF start $orfStart" }
        require((cdsStart - orfStart) % 3 == 0) { "CDS is out of frame with the vector ORF at $orfStart" }
        var i = orfStart
        while (i + 3 <= cdsStart) {
            val codon = construct.substring(i, i + 3)
            check(codon !in setOf("TAA", "TAG", "TGA")) { "In-frame stop $codon at $i between the vector ORF and the CDS" }
            i += 3
        }
    }

    /** All start positions of [pattern] in [text], including overlapping matches. */
    internal fun occurrences(text: String, pattern: String): List<Int> {
        val hits = mutableListOf<Int>()
        var i = text.indexOf(pattern)
        while (i >= 0) { hits += i; i = text.indexOf(pattern, i + 1) }
        return hits
    }
}

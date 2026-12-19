package biokt.cloning

/** Cut geometry for a fixed-sequence restriction enzyme. Offsets are zero-based positions relative to the
 * first base of the recognition sequence, on the top strand: the top strand is cut before [topCut] and the
 * bottom strand before [bottomCut]. Equal offsets give blunt ends; otherwise the region between them is a
 * single-stranded overhang (5′ when bottomCut > topCut for the right-hand fragment, 3′ otherwise).
 */
data class EnzymeGeometry(val name: String, val recognition: String, val topCut: Int, val bottomCut: Int) {
    init {
        require(recognition.all { it in "ACGT" }) { "$name recognition must be unambiguous" }
        require(topCut in 0..recognition.length && bottomCut in 0..recognition.length) { "$name cut outside site" }
    }

    /** Overhang region [lo, hi) in top-strand coordinates relative to the site start. Empty for blunt cutters. */
    val overhangLow: Int get() = minOf(topCut, bottomCut)
    val overhangHigh: Int get() = maxOf(topCut, bottomCut)

    companion object {
        /** Cut positions as published for each enzyme (NEB/REBASE convention). Recognition sequences are checked
         * against [biokt.RestrictionEnzymes.ENZYMES] by tests.
         */
        val ALL: Map<String, EnzymeGeometry> = listOf(
            EnzymeGeometry("EcoRI", "GAATTC", 1, 5),
            EnzymeGeometry("BamHI", "GGATCC", 1, 5),
            EnzymeGeometry("HindIII", "AAGCTT", 1, 5),
            EnzymeGeometry("XhoI", "CTCGAG", 1, 5),
            EnzymeGeometry("NotI", "GCGGCCGC", 2, 6),
            EnzymeGeometry("SalI", "GTCGAC", 1, 5),
            EnzymeGeometry("SmaI", "CCCGGG", 3, 3),
            EnzymeGeometry("MluI", "ACGCGT", 1, 5),
            EnzymeGeometry("NcoI", "CCATGG", 1, 5),
            EnzymeGeometry("NdeI", "CATATG", 2, 4),
            EnzymeGeometry("XbaI", "TCTAGA", 1, 5),
            EnzymeGeometry("BglII", "AGATCT", 1, 5),
            EnzymeGeometry("KpnI", "GGTACC", 5, 1),
            EnzymeGeometry("SacI", "GAGCTC", 5, 1),
            EnzymeGeometry("MfeI", "CAATTG", 1, 5),
            EnzymeGeometry("PacI", "TTAATTAA", 5, 3),
            EnzymeGeometry("SphI", "GCATGC", 5, 1),
            EnzymeGeometry("SpeI", "ACTAGT", 1, 5),
            EnzymeGeometry("StuI", "AGGCCT", 3, 3),
            EnzymeGeometry("NsiI", "ATGCAT", 5, 1),
            EnzymeGeometry("AscI", "GGCGCGCC", 2, 6)
        ).associateBy { it.name }

        fun get(name: String): EnzymeGeometry =
            ALL[name] ?: throw IllegalArgumentException("No cut geometry for enzyme: $name")
    }
}

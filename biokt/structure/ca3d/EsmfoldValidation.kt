package biokt.structure.ca3d

import biokt.structure.BackboneGeometry
import biokt.structure.BackboneResidue
import biokt.structure.PdbResidue
import biokt.structure.PdbStructure
import biokt.structure.Point3D
import java.io.File
import java.util.Locale
import kotlin.math.sqrt

/**
 * Kotlin validation of the ESMFold model (construct_esmfold.pdb), with no Python.
 *
 * Reports Cα–Cα bond statistics, close non-neighbour Cα pairs, coarse Ramachandran region counts from
 * phi/psi (BackboneGeometry, N/CA/C atoms) and per-segment pLDDT (B-factor column of CA, segments 1-199
 * and 200-end). The results are written as a TSV and compared with construct_esmfold_summary.tsv.
 *
 * Ramachandran regions are coarse rectangles chosen for this report, not MolProbity contours. Gly and Pro are
 * counted with the other residues. Each row is also checked against the Python summary when the summary has
 * the same metric.
 */
object EsmfoldValidation {

    /** Cα–Cα distance window for consecutive residues (trans peptide Cα–Cα is about 3.8 Å). */
    private const val BOND_MIN = 3.6
    private const val BOND_MAX = 4.0

    /** Non-neighbour pairs (|resSeq difference| >= 2) closer than these distances, in Å. */
    private const val CLOSE_PAIR = 4.0
    private const val CLOSE_CLASH = 3.0

    /** Python values are rounded to 2 (mean pLDDT) or 3 (fractions) decimals. */
    private const val TOL_MEAN = 0.005
    private const val TOL_FRACTION = 0.0005

    private data class Row(
        val section: String,
        val metric: String,
        val value: String,
        val python: String = "",
        val status: String = ""
    )

    fun run(pdb: File, outTsv: File, summaryTsv: File) {
        val structure = PdbStructure.read(pdb)
        val chain = structure.chains.first()
        val residues = structure.chain(chain).filter { it.atom("CA") != null }
        val segments = contiguousSegments(residues)
        val rows = mutableListOf<Row>()

        // --- Overall counts -------------------------------------------------------------------
        rows += Row("overall", "residues", residues.size.toString())
        rows += Row("overall", "ca_atoms", residues.count { it.atom("CA") != null }.toString())
        rows += Row("overall", "contiguous_segments", segments.size.toString())

        // --- Cα–Cα bond statistics (consecutive residues within one contiguous segment) ----------
        val bonds = segments.flatMap { seg ->
            seg.zipWithNext { a, b -> dist(a.atom("CA")!!, b.atom("CA")!!) }
        }
        rows += Row("ca_bond", "pairs", bonds.size.toString())
        rows += Row("ca_bond", "mean_A", fmt(bonds.average(), 3))
        rows += Row("ca_bond", "sd_A", fmt(stdev(bonds), 3))
        rows += Row("ca_bond", "min_A", fmt(bonds.min(), 3))
        rows += Row("ca_bond", "max_A", fmt(bonds.max(), 3))
        rows += Row("ca_bond", "outside_${BOND_MIN}_${BOND_MAX}_A", bonds.count { it < BOND_MIN || it > BOND_MAX }.toString())

        // --- Close non-neighbour Cα pairs (|resSeq_i - resSeq_j| >= 2) -----------------------------
        val ca = residues.map { it.atom("CA")!! }
        val seqs = residues.map { it.resSeq }
        var closeCount = 0
        var clashCount = 0
        var minDist = Double.MAX_VALUE
        var minPair = ""
        for (i in ca.indices) {
            for (j in i + 1 until ca.size) {
                if (seqs[j] - seqs[i] < 2) continue
                val d = dist(ca[i], ca[j])
                if (d < CLOSE_PAIR) closeCount++
                if (d < CLOSE_CLASH) clashCount++
                if (d < minDist) {
                    minDist = d
                    minPair = "${seqs[i]}-${seqs[j]}"
                }
            }
        }
        rows += Row("ca_nonlocal", "pairs_below_${CLOSE_PAIR}_A", closeCount.toString())
        rows += Row("ca_nonlocal", "pairs_below_${CLOSE_CLASH}_A", clashCount.toString())
        rows += Row("ca_nonlocal", "min_nonlocal_A", fmt(minDist, 3))
        rows += Row("ca_nonlocal", "min_nonlocal_pair", minPair)

        // --- Ramachandran regions from phi/psi (N, CA, C) -----------------------------------------
        val regionCounts = linkedMapOf("alpha_right" to 0, "beta" to 0, "left_alpha" to 0, "other" to 0)
        var scored = 0
        var missing = 0
        for (seg in segments) {
            val backbone = seg.map { BackboneResidue("$chain:${it.resSeq}", it.atom("N"), it.atom("CA"), it.atom("C")) }
            for (angles in BackboneGeometry.analyze(backbone)) {
                val phi = angles.phi
                val psi = angles.psi
                if (phi == null || psi == null) {
                    missing++
                    continue
                }
                scored++
                regionCounts[region(phi, psi)] = regionCounts.getValue(region(phi, psi)) + 1
            }
        }
        rows += Row("ramachandran", "scored_residues", scored.toString())
        rows += Row("ramachandran", "missing_phi_or_psi", missing.toString())
        for ((name, count) in regionCounts) {
            rows += Row("ramachandran", name, count.toString())
        }

        // --- pLDDT per segment (CA B-factor) ------------------------------------------------------
        val segBoundary = 199
        val seg1 = residues.filter { it.resSeq <= segBoundary }
        val seg2 = residues.filter { it.resSeq > segBoundary }
        for ((name, group) in listOf("1-199" to seg1, "200-${seqs.max()}" to seg2)) {
            addPlddtRows(rows, "plddt_$name", group.map { it.atoms["CA"]!!.tempFactor })
        }
        val allPlddt = residues.map { it.atoms["CA"]!!.tempFactor }
        addPlddtRows(rows, "plddt_overall", allPlddt)

        // --- Python summary check -----------------------------------------------------------------
        val python = readSummary(summaryTsv)
        val checked = checkAgainstPython(rows, python)
        val mismatches = checked.count { it.status == "MISMATCH" }
        val finalRows = checked

        // --- Write TSV and report -----------------------------------------------------------------
        outTsv.parentFile?.mkdirs()
        outTsv.printWriter().use { w ->
            w.println("section\tmetric\tvalue\tpython\tstatus")
            for (r in finalRows) w.println("${r.section}\t${r.metric}\t${r.value}\t${r.python}\t${r.status}")
        }
        for (r in finalRows) println("${r.section}\t${r.metric}\t${r.value}" +
            (if (r.status.isNotEmpty()) "\tpython=${r.python}\t${r.status}" else ""))
        println("Python checks: ${checked.count { it.status.isNotEmpty() }} compared, $mismatches mismatch(es)")
        println("wrote ${outTsv.path}")
    }

    /** Splits residues into runs where resSeq increments by 1, so that gaps do not form false bonds. */
    internal fun contiguousSegments(residues: List<PdbResidue>): List<List<PdbResidue>> {
        val out = mutableListOf<MutableList<PdbResidue>>()
        for (r in residues) {
            val last = out.lastOrNull()?.last()
            if (last != null && r.resSeq == last.resSeq + 1) out.last().add(r) else out.add(mutableListOf(r))
        }
        return out
    }

    private fun addPlddtRows(rows: MutableList<Row>, label: String, values: List<Double>) {
        rows += Row(label, "residues", values.size.toString())
        rows += Row(label, "mean_plddt", fmt(values.average(), 2))
        rows += Row(label, "plddt_ge_70_fraction", fmt(values.count { it >= 70.0 }.toDouble() / values.size, 3))
        rows += Row(label, "plddt_ge_90_fraction", fmt(values.count { it >= 90.0 }.toDouble() / values.size, 3))
        rows += Row(label, "plddt_lt_50_fraction", fmt(values.count { it < 50.0 }.toDouble() / values.size, 3))
    }

    /** Coarse region of a phi/psi pair (degrees). Checked in order: left-handed, beta, right-handed alpha. */
    internal fun region(phi: Double, psi: Double): String = when {
        phi in 30.0..110.0 && psi in -30.0..100.0 -> "left_alpha"
        phi in -180.0..-45.0 && (psi >= 90.0 || psi <= -150.0) -> "beta"
        phi in -160.0..-20.0 && psi in -100.0..50.0 -> "alpha_right"
        else -> "other"
    }

    private fun readSummary(file: File): Map<String, String> {
        if (!file.exists()) return emptyMap()
        return file.readLines().drop(1).filter { it.contains('\t') }
            .associate { line -> line.split('\t').let { it[0] to it[1] } }
    }

    /** Fills the python and status columns of the rows that correspond to a metric in the Python summary. */
    private fun checkAgainstPython(rows: List<Row>, python: Map<String, String>): List<Row> {
        // Map Kotlin metrics to the Python summary names (the overall section only).
        val pairs = mapOf(
            "residues" to "residues",
            "ca_atoms" to "ca_atoms",
            "mean_plddt" to "mean_plddt",
            "plddt_ge_70_fraction" to "plddt_ge_70_fraction",
            "plddt_ge_90_fraction" to "plddt_ge_90_fraction"
        )
        return rows.map { row ->
            val pyKey = if (row.section == "plddt_overall" || row.section == "overall") pairs[row.metric] else null
            val pyValue = pyKey?.let { python[it] }
            if (pyValue == null) return@map row
            val ours = row.value.toDouble()
            val theirs = pyValue.toDouble()
            val tol = when (row.metric) {
                "residues", "ca_atoms" -> 0.0
                "mean_plddt" -> TOL_MEAN
                else -> TOL_FRACTION
            }
            val status = if (kotlin.math.abs(ours - theirs) <= tol) "MATCH" else "MISMATCH"
            row.copy(python = pyValue, status = status)
        }
    }

    private fun dist(a: Point3D, b: Point3D): Double {
        val dx = a.x - b.x
        val dy = a.y - b.y
        val dz = a.z - b.z
        return sqrt(dx * dx + dy * dy + dz * dz)
    }

    private fun stdev(xs: List<Double>): Double {
        val mean = xs.average()
        return sqrt(xs.sumOf { (it - mean) * (it - mean) } / (xs.size - 1))
    }

    private fun fmt(v: Double, digits: Int): String = String.format(Locale.ROOT, "%.${digits}f", v)
}

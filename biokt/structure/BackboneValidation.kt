package biokt.structure

import kotlin.math.sqrt

/** Generic peptide restraints from the wwPDB mmCIF CHEM_LINK_BOND dictionary example
 * (Engh & Huber, 1991). These are not residue- or conformation-specific restraints.
 */
enum class PeptideBondReference(val mean: Double, val sigma: Double) {
    N_CA(1.458, 0.019), CA_C(1.525, 0.021), C_N(1.329, 0.014)
}

data class BackboneBond(val from: String, val to: String, val lengthAngstrom: Double) {
    fun standardizedDeviation(reference: PeptideBondReference): Double =
        (lengthAngstrom - reference.mean) / reference.sigma
}
data class BackboneReport(
    val angles: List<BackboneAngles>,
    val missingAtoms: List<String>,
    val bondLengths: List<BackboneBond>
) {
    /** Select measured bonds using a caller-specified absolute standard-deviation threshold. */
    fun genericBondOutliers(threshold: Double): List<BackboneBond> {
        require(threshold.isFinite() && threshold > 0)
        return bondLengths.filter { bond ->
            val reference = when (bond.from.substringAfterLast('/') to bond.to.substringAfterLast('/')) {
                "N" to "CA" -> PeptideBondReference.N_CA
                "CA" to "C" -> PeptideBondReference.CA_C
                "C" to "N" -> PeptideBondReference.C_N
                else -> error("Unsupported backbone bond: $bond")
            }
            kotlin.math.abs(bond.standardizedDeviation(reference)) >= threshold
        }
    }
}

object BackboneValidation {
    /** Analyze one continuous chain segment. Residue IDs must uniquely identify its residues. */
    fun inspect(segment: List<BackboneResidue>): BackboneReport {
        require(segment.all { it.id.isNotBlank() } && segment.distinctBy { it.id }.size == segment.size)
        val missing = mutableListOf<String>()
        val bonds = mutableListOf<BackboneBond>()
        fun record(from: String, a: Point3D?, to: String, b: Point3D?) {
            if (a != null && b != null) {
                val delta = a - b
                bonds.add(BackboneBond(from, to, sqrt(delta.dot(delta))))
            }
        }
        for ((i, r) in segment.withIndex()) {
            for ((name, point) in listOf("N" to r.n, "CA" to r.ca, "C" to r.c)) {
                if (point == null) missing.add("${r.id}/$name")
            }
            record("${r.id}/N", r.n, "${r.id}/CA", r.ca)
            record("${r.id}/CA", r.ca, "${r.id}/C", r.c)
            segment.getOrNull(i + 1)?.let { next -> record("${r.id}/C", r.c, "${next.id}/N", next.n) }
        }
        return BackboneReport(BackboneGeometry.analyze(segment), missing, bonds)
    }
}

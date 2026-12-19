package biokt.dynamics

import biokt.structure.Point3D
import biokt.immunology.CellHomeostasis
import kotlin.math.*
import kotlin.test.*

class DynamicsTest {
    private val tetrahedron = listOf(Point3D(1.0,1.0,1.0), Point3D(1.0,-1.0,-1.0),
        Point3D(-1.0,1.0,-1.0),Point3D(-1.0,-1.0,1.0))

    @Test fun tetrahedronSpectrumAndModeResiduals() {
        val network = ElasticNetwork.analyze(tetrahedron,3.0)
        assertEquals(6,network.contacts)
        assertEquals(6,network.zeroModes)
        val expected = listOf(1.0,1.0,2.0,2.0,2.0,4.0)
        for ((mode,value) in network.modes.zip(expected)) {
            assertEquals(value,mode.eigenvalue,1e-9)
            assertEquals(1.0,mode.displacement.sumOf { it.dot(it) },1e-9)
            for (i in tetrahedron.indices) {
                val f = DoubleArray(3)
                for (j in tetrahedron.indices.filter { it != i }) {
                    val d = tetrahedron[i]-tetrahedron[j]
                    val scale = d.dot(mode.displacement[i]-mode.displacement[j])/d.dot(d)
                    f[0]+=scale*d.x; f[1]+=scale*d.y; f[2]+=scale*d.z
                }
                val v = mode.displacement[i]
                listOf(v.x,v.y,v.z).forEachIndexed { k,x -> assertEquals(value*x,f[k],1e-9) }
            }
        }
        network.relativeMeanSquareFluctuation.forEach { assertEquals(1.0,it,1e-9) }
        assertEquals(12,ElasticNetwork.analyze(tetrahedron,1.0).zeroModes)
    }

    @Test fun alignmentRemovesRigidMotionAndRetainsExpansion() {
        fun moved(scale: Double) = tetrahedron.map { Point3D(3+scale*it.y,-4+scale*it.z,10+scale*it.x) }
        Trajectory.alignedRmsf(tetrahedron,sequenceOf(tetrahedron,moved(1.0))).forEach {
            assertEquals(0.0,it,1e-10)
        }
        Trajectory.alignedRmsf(tetrahedron,sequenceOf(tetrahedron,moved(2.0))).forEach {
            assertEquals(sqrt(3.0)/2,it,1e-10)
        }
        assertFailsWith<IllegalArgumentException> { Trajectory.alignedRmsf(tetrahedron,emptySequence()) }
    }

    @Test fun restingCellAnalyticControls() {
        assertEquals(50.0,CellHomeostasis(0.0,ln(2.0)).count(100.0,1.0),1e-10)
        assertEquals(23.0,CellHomeostasis(2.0,0.0).count(3.0,10.0))
        assertEquals(10.0,CellHomeostasis(2.0,0.2).count(10.0,5.0),1e-10)
    }
}

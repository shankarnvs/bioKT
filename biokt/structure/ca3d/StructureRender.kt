package biokt.structure.ca3d

import java.awt.BasicStroke
import java.awt.Color
import java.awt.Font
import java.awt.RenderingHints
import java.awt.image.BufferedImage
import java.io.File
import javax.imageio.ImageIO
import kotlin.math.cos
import kotlin.math.max
import kotlin.math.min
import kotlin.math.sin
import kotlin.math.sqrt

/**
 * Renders a C-alpha trace to PNG with the JDK only (java.awt, javax.imageio). Orthographic projection:
 * rotate about z by [azimuthDeg], then tilt about x by [elevationDeg]. Segments are drawn back to front.
 */
object StructureRender {

    data class Legend(val colour: Color, val label: String)

    /** Colours for the predicted secondary structure: helix red, strand blue, coil grey. */
    val SS_COLOURS: Map<Char, Color> = mapOf(
        'H' to Color(0xd6, 0x27, 0x28),
        'E' to Color(0x1f, 0x77, 0xb4),
        'C' to Color(0x9e, 0x9e, 0x9e),
    )
    val SS_LEGEND = listOf(Legend(SS_COLOURS['H']!!, "helix"), Legend(SS_COLOURS['E']!!, "strand"), Legend(SS_COLOURS['C']!!, "coil"))

    /** pLDDT bins as in the Python renderer. */
    fun plddtColour(v: Double): Color = when {
        v >= 90 -> Color(0x00, 0x53, 0xd6)
        v >= 70 -> Color(0x65, 0xcb, 0xf3)
        v >= 50 -> Color(0xff, 0xdb, 0x13)
        else -> Color(0xff, 0x7d, 0x45)
    }
    val PLDDT_LEGEND = listOf(
        Legend(plddtColour(90.0), "pLDDT >= 90"),
        Legend(plddtColour(70.0), "70-90"),
        Legend(plddtColour(50.0), "50-70"),
        Legend(plddtColour(0.0), "< 50"),
    )

    fun render(
        coords: DoubleArray,
        colours: Array<Color>,
        title: String,
        legend: List<Legend>,
        out: File,
        azimuthDeg: Double = -60.0,
        elevationDeg: Double = 20.0,
        width: Int = 1400,
        height: Int = 1400,
    ) {
        System.setProperty("java.awt.headless", "true")
        val n = coords.size / 3
        require(colours.size >= n - 1) { "need one colour per bond" }

        // centre and rotate
        var mx = 0.0; var my = 0.0; var mz = 0.0
        for (i in 0 until n) { mx += coords[3 * i]; my += coords[3 * i + 1]; mz += coords[3 * i + 2] }
        mx /= n; my /= n; mz /= n
        val a = Math.toRadians(azimuthDeg)
        val e = Math.toRadians(elevationDeg)
        val px = DoubleArray(n); val py = DoubleArray(n); val pz = DoubleArray(n)
        var maxR = 1e-9
        for (i in 0 until n) {
            val x = coords[3 * i] - mx
            val y = coords[3 * i + 1] - my
            val z = coords[3 * i + 2] - mz
            val x1 = x * cos(a) - y * sin(a)
            val y1 = x * sin(a) + y * cos(a)
            val y2 = y1 * cos(e) - z * sin(e)
            val z2 = y1 * sin(e) + z * cos(e)
            px[i] = x1; py[i] = y2; pz[i] = z2
            maxR = max(maxR, sqrt(x1 * x1 + y2 * y2))
        }

        val img = BufferedImage(width, height, BufferedImage.TYPE_INT_RGB)
        val g = img.createGraphics()
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON)
        g.color = Color.WHITE
        g.fillRect(0, 0, width, height)

        val plotH = height * 0.85
        val scale = min(width * 0.42, plotH * 0.42) / maxR
        val cx = width / 2.0
        val cy = plotH / 2.0 + height * 0.06

        // draw bonds back to front
        val order = (0 until n - 1).sortedBy { (pz[it] + pz[it + 1]) / 2 }
        g.stroke = BasicStroke(3f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND)
        for (i in order) {
            g.color = colours[i]
            g.drawLine(
                (cx + scale * px[i]).toInt(), (cy - scale * py[i]).toInt(),
                (cx + scale * px[i + 1]).toInt(), (cy - scale * py[i + 1]).toInt(),
            )
        }

        // termini
        g.color = Color(0x00, 0x80, 0x00)
        val nx = (cx + scale * px[0]).toInt(); val ny = (cy - scale * py[0]).toInt()
        g.fillPolygon(intArrayOf(nx - 10, nx + 10, nx), intArrayOf(ny + 8, ny + 8, ny - 12), 3)
        g.color = Color.BLACK
        val cxp = (cx + scale * px[n - 1]).toInt(); val cyp = (cy - scale * py[n - 1]).toInt()
        g.fillRect(cxp - 7, cyp - 7, 14, 14)

        // title and legend
        g.color = Color.BLACK
        g.font = Font(Font.SANS_SERIF, Font.PLAIN, 34)
        val fm = g.fontMetrics
        g.drawString(title, (width - fm.stringWidth(title)) / 2, 50)
        g.font = Font(Font.SANS_SERIF, Font.PLAIN, 28)
        val lfm = g.fontMetrics
        var lx = 40
        val ly = height - 40
        for (item in legend) {
            g.color = item.colour
            g.fillRect(lx, ly - 22, 46, 14)
            g.color = Color.BLACK
            g.drawString(item.label, lx + 56, ly)
            lx += 56 + lfm.stringWidth(item.label) + 50
        }

        g.dispose()
        out.parentFile?.mkdirs()
        ImageIO.write(img, "png", out)
    }
}

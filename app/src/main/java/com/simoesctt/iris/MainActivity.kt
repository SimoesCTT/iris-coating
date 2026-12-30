package com.simoesctt.iris

import android.app.Activity
import android.content.Context
import android.content.Intent
import android.graphics.Canvas
import android.graphics.Color
import android.graphics.Paint
import android.os.Bundle
import android.view.View
import android.widget.*

object RustCore {
    init { System.loadLibrary("iris_core") }
    external fun nativeAnalyze(args: String): String
    external fun nativeVersion(): String
}

object IrisRules {
    val presets = listOf("MgF2 quarter-wave AR", "Broadband AR (4-layer, needle-designed)",
        "Bragg high reflector (18 layers)", "Dichroic edge filter (15 layers)",
        "50/50 beamsplitter", "Protected silver mirror",
        "Protected aluminium mirror", "Bare BK7 (reference)",
        "Laser line mirror HfO2/SiO2 (22 layers)", "Notch / rugate-style reflector (16 layers)",
        "Gold mirror (protected)", "ITO transparent conductor", "IR hot mirror ZnS/MgF2 (12 layers)",
        "Triple-band AR seed (6-layer)", "Apodized Bragg (20 layers)")
    fun args(preset: Int, designNm: Double, angle: Double) =
        "$preset,${designNm.coerceIn(300.0, 1500.0)},${angle.coerceIn(0.0, 75.0)}"
    fun parseData(report: String): List<Triple<Float, Float, Float>> =
        report.lineSequence().filter { it.startsWith("DATA ") }.mapNotNull {
            val p = it.removePrefix("DATA ").split(",")
            if (p.size == 3) Triple(p[0].toFloat(), p[1].toFloat(), p[2].toFloat()) else null
        }.toList()
}

class SpectrumView(ctx: Context) : View(ctx) {
    var data: List<Triple<Float, Float, Float>> = emptyList()
    private val gold = Paint().apply { color = Color.rgb(212, 175, 55); strokeWidth = 4f; style = Paint.Style.STROKE }
    private val green = Paint().apply { color = Color.rgb(90, 200, 140); strokeWidth = 4f; style = Paint.Style.STROKE }
    private val grid = Paint().apply { color = Color.rgb(70, 70, 90); strokeWidth = 1f }
    override fun onDraw(c: Canvas) {
        super.onDraw(c)
        c.drawColor(Color.rgb(20, 20, 28))
        if (data.size < 2) return
        val wMin = data.first().first; val wMax = data.last().first
        fun x(w: Float) = (w - wMin) / (wMax - wMin) * width
        fun y(pct: Float) = height - pct.coerceIn(0f, 100f) / 100f * height
        for (g in listOf(0f, 25f, 50f, 75f, 100f)) c.drawLine(0f, y(g), width.toFloat(), y(g), grid)
        for (i in 1 until data.size) {
            c.drawLine(x(data[i-1].first), y(data[i-1].second), x(data[i].first), y(data[i].second), gold)
            c.drawLine(x(data[i-1].first), y(data[i-1].third), x(data[i].first), y(data[i].third), green)
        }
    }
}

class MainActivity : Activity() {
    override fun onCreate(savedInstanceState: Bundle?) {
        super.onCreate(savedInstanceState)
        val gold = Color.rgb(212, 175, 55); val cream = Color.rgb(238, 230, 210)
        val root = LinearLayout(this).apply {
            orientation = LinearLayout.VERTICAL; setPadding(36, 36, 36, 36)
            setBackgroundColor(Color.rgb(12, 12, 18))
        }
        root.addView(TextView(this).apply { text = "IRIS"; textSize = 36f; setTextColor(gold) })
        root.addView(TextView(this).apply {
            text = "Thin-film optical coating designer — offline, Rust core.\nR % gold, T % green."
            setTextColor(cream)
        })
        val spinner = Spinner(this)
        spinner.adapter = ArrayAdapter(this, android.R.layout.simple_spinner_dropdown_item, IrisRules.presets)
        spinner.setSelection(1)
        root.addView(spinner)
        val design = EditText(this).apply { hint = "Design wavelength nm (550)"; setText("550"); setTextColor(cream) }
        val angle = EditText(this).apply { hint = "Angle degrees (0)"; setText("0"); setTextColor(cream) }
        root.addView(design); root.addView(angle)
        val chart = SpectrumView(this)
        root.addView(chart, LinearLayout.LayoutParams(-1, 520))
        val out = TextView(this).apply { setTextColor(cream); textSize = 14f }
        var lastReport = ""
        root.addView(Button(this).apply {
            text = "Analyze coating"
            setOnClickListener {
                lastReport = RustCore.nativeAnalyze(IrisRules.args(
                    spinner.selectedItemPosition,
                    design.text.toString().toDoubleOrNull() ?: 550.0,
                    angle.text.toString().toDoubleOrNull() ?: 0.0))
                chart.data = IrisRules.parseData(lastReport); chart.invalidate()
                out.text = lastReport.lineSequence().filter { !it.startsWith("DATA ") }.joinToString("\n")
            }
        })
        root.addView(Button(this).apply {
            text = "Share report + spectrum CSV"
            setOnClickListener {
                val csv = "wavelength_nm,R_pct,T_pct\n" + IrisRules.parseData(lastReport)
                    .joinToString("\n") { "${it.first.toInt()},${it.second},${it.third}" }
                startActivity(Intent.createChooser(Intent(Intent.ACTION_SEND).apply {
                    type = "text/plain"; putExtra(Intent.EXTRA_SUBJECT, "Iris coating design")
                    putExtra(Intent.EXTRA_TEXT, out.text.toString() + "\n" + csv)
                }, "Share Iris design"))
            }
        })
        root.addView(TextView(this).apply {
            text = "Full Iris: desktop GUI + Android + CLI. US\$29 download, no refunds.\nSupport amexsimoes@gmail.com"
            setTextColor(cream)
        })
        root.addView(ScrollView(this).apply { addView(out) })
        setContentView(root)
    }
}

package com.simoesctt.iris
import org.junit.Assert.*
import org.junit.Test
class IrisRulesTest {
    @Test fun argsClamp() { assertEquals("1,1500.0,75.0", IrisRules.args(1, 9999.0, 99.0)) }
    @Test fun parseData() {
        val d = IrisRules.parseData("x\nDATA 550,0.23,99.77\nDATA 560,0.30,99.70\n")
        assertEquals(2, d.size); assertEquals(550f, d[0].first)
    }
    @Test fun presets() { assertEquals(15, IrisRules.presets.size) }
}

"""
siRNA transfection - OT-2, 96-well (P300 single left, P20 single right)
Team X, MRes SSB Opentrons Hackathon 2026. Client: Maria Weinert, Skene lab.

WHAT THE ROBOT DOES
  0. Medium change - only here if MEDIUM_CHANGE_FIRST is True.
  1. P300: Opti-MEM into each prep well and into the master-mix tube(s).
  2. P20:  siRNA / scrambled / water into each prep well. Fresh tip each.
  3. P20:  neat Lipofectamine into the master mix. P300 mixes it. Stand.
  4. P300: master mix into each prep well and mix. These are the complexes.
  5. Incubate. By default the medium change happens during this wait.
  6. P20:  one drop (<= 20 uL) of complex per well, released 2 mm above the rim,
           so the tip never touches the cells. One tip per condition.

Medium change: the P300 pulls spent medium to waste from REMOVE_Z above the
floor (one tip per column), then tops each well up with growth medium (one
clean tip). You choose the volume left on the cells; the top-up is worked out.

NOT AUTOMATED: cell plating, the 24-96 h incubation, the 16 h medium change.
"""

import math
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "siRNA transfection, 96-well high throughput (P300 + P20)",
    "author": "Team X, MRes SSB 2026",
}

REMOVE_Z = 1.0             # mm above the cell-well floor when removing medium;
                           # leaves ~37 uL on the cells (1 mm x 37 mm2 floor)

DELIVER_Z_FROM_TOP = 2.0   # mm above the cell-well rim where the drop is released
MEDIUM_CHANGE_FIRST = False
SECONDS_PER_EXCHANGE_WELL = 12.0   # estimate; sets the wait after the exchange

# ---- Labware and deck -------------------------------------------------------
CELLS_PLATE = "corning_96_wellplate_360ul_flat"
PREP_PLATE = "corning_96_wellplate_360ul_flat"   # V-bottom intended
TUBE_RACK = "opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap"
RESERVOIR = "nest_12_reservoir_15ml"
WASTE_LABWARE = "nest_1_reservoir_195ml"
TIPS_300, TIPS_20 = "opentrons_96_tiprack_300ul", "opentrons_96_tiprack_20ul"

SLOT_CELLS, SLOT_PREP, SLOT_TIPS_20 = 1, 2, 3
SLOT_WASTE, SLOT_RESERVOIR, SLOT_TIPS_300 = 4, 5, 6   # waste right above cells
SLOT_TUBES = 7
SLOTS_300_EXTRA, SLOTS_20_EXTRA = [], []   # add 8 or 9 if asked

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Tube rack: A1-A4 fixed, A5 onward siRNAs ---------------------------------
TUBE_LIPO, TUBE_MIX, TUBE_WATER, TUBE_SCRAMBLED = "A1", "A2", "A3", "A4"
SIRNA_POSITIONS = (["A5", "A6"] + ["%s%d" % (r, i) for r in "BCD"
                                   for i in range(1, 7)])
MIX_SPLIT_THRESHOLD = 1200.0   # uL; above this the mix uses spare tubes too

# ---- Reservoir: the two liquids at opposite ends ----------------------------
GROWTH_CHANNELS, OPTIMEM_CHANNELS = ["A1", "A2"], ["A12", "A11"]
RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH = 500.0, 3.0   # uL, mm
RESERVOIR_FILL_MAX, WASTE_MAX = 14000.0, 150000.0

# ---- Plate map: conditions down the rows, replicates across -----------------
FIRST_COLUMN, PREP_FIRST_COLUMN, ROWS_PER_BLOCK = 2, 1, 8

# ---- Volumes ----------------------------------------------------------------
EXCESS = 1.15
PREP_DEAD, TUBE_DEAD, TUBE_MAX, TUBE_LOAD_STEP = 10.0, 15.0, 1500.0, 5.0
P20_MIN, P20_CAP = 1.0, 19.5
P300_MIN, P300_CAP = 20.0, 299.5

# ---- Handling ---------------------------------------------------------------
ASPIRATE_RATE, BULK_RATE, GENTLE_RATE = 0.4, 1.0, 0.3
SUBMERGE = 2.0             # mm under the surface a tip aims for
DISPENSE_FROM_TOP = -2.0   # mm below the rim for bulk dispensing
MIN_Z = 1.0                # lowest aim anywhere
TOUCH_SPEED = 20           # mm/s
# Mixing: passes over the volume, and a cap on strokes. Complexes get fewer.
MIX_PASSES_MIX, MIX_REPS_MAX_MIX = 2.0, 25
MIX_PASSES_CPLX, MIX_REPS_MAX_CPLX = 1.5, 12
MIX_REPS_MIN = 3
# 1.5 mL tube cone, used to find the liquid surface in a source tube
EP_CONE_UL, EP_CONE_MM, EP_BARREL_UL_PER_MM = 320.0, 17.0, 59.4


def add_parameters(parameters):
    parameters.add_int(variable_name="n_sirna", display_name="Number of siRNAs",
                       description="Targeting siRNAs, loaded A5 onward",
                       default=20, minimum=1, maximum=20)
    parameters.add_int(variable_name="replicates",
                       display_name="Replicate wells per condition",
                       default=3, minimum=2, maximum=12)
    parameters.add_float(variable_name="sirna_ul",
                         display_name="siRNA per well (uL)",
                         description="Of the working stock",
                         default=1.3, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(variable_name="reagent_ul",
                         display_name="Lipofectamine per well (uL)",
                         default=0.2, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(variable_name="dose_ul", display_name="Dose per well (uL)",
                         description="Complex onto the cells, one P20 aspiration",
                         default=20.0, minimum=5.0, maximum=20.0, unit="uL")
    parameters.add_float(variable_name="well_target_ul",
                         display_name="Medium left on cells (uL)",
                         description="After the change; the top-up follows",
                         default=100.0, minimum=40.0, maximum=300.0, unit="uL")
    parameters.add_float(variable_name="arrival_ul",
                         display_name="Medium cells arrive in (uL)",
                         default=200.0, minimum=50.0, maximum=350.0, unit="uL")
    parameters.add_int(variable_name="stand_min",
                       display_name="Lipid stand time (min)",
                       default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(variable_name="incubation_min",
                       display_name="Complex incubation (min)",
                       default=20, minimum=1, maximum=60, unit="min")
    for var, name, desc in [
            ("use_scrambled", "Scrambled control", None),
            ("use_vehicle", "Water vehicle control", None),
            ("use_reagent_only", "Reagent-only control", None),
            ("use_untreated", "Untransfected control",
             "Medium change only. No lipid, no siRNA."),
            ("mix_sirna", "Mix after adding siRNA", "Good practice, not crucial")]:
        kw = {"description": desc} if desc else {}
        parameters.add_bool(variable_name=var, display_name=name, default=True, **kw)


def run(protocol: protocol_api.ProtocolContext):

    p, say, reps = protocol.params, protocol.comment, protocol.params.replicates

    # ---- Deck ---------------------------------------------------------------
    cells = protocol.load_labware(CELLS_PLATE, SLOT_CELLS)
    prep = protocol.load_labware(PREP_PLATE, SLOT_PREP)
    tubes = protocol.load_labware(TUBE_RACK, SLOT_TUBES)
    reservoir = protocol.load_labware(RESERVOIR, SLOT_RESERVOIR)
    waste = protocol.load_labware(WASTE_LABWARE, SLOT_WASTE)
    racks300 = [protocol.load_labware(TIPS_300, s)
                for s in [SLOT_TIPS_300] + SLOTS_300_EXTRA]
    racks20 = [protocol.load_labware(TIPS_20, s)
               for s in [SLOT_TIPS_20] + SLOTS_20_EXTRA]
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=racks300)
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=racks20)

    def area(w):
        """Floor area of a well, read off the labware definition."""
        if getattr(w, "diameter", None):
            return math.pi * (w.diameter / 2.0) ** 2
        return w.length * w.width

    cells_area, cells_depth = area(cells["A1"]), cells["A1"].depth
    cells_max = cells["A1"].max_volume
    prep_area, prep_max = area(prep["A1"]), prep["A1"].max_volume
    res_ref = reservoir[GROWTH_CHANNELS[0]]
    res_area = area(res_ref)

    # ---- Conditions ---------------------------------------------------------
    conditions = [{"name": "siRNA-%02d" % (i + 1), "kind": "sirna",
                   "source": SIRNA_POSITIONS[i]} for i in range(p.n_sirna)]
    for use, name, kind, src in [
            (p.use_scrambled, "scrambled", "sirna", TUBE_SCRAMBLED),
            (p.use_vehicle, "water vehicle", "vehicle", TUBE_WATER),
            (p.use_reagent_only, "reagent-only", "reagent_only", None),
            (p.use_untreated, "untransfected", "untreated", None)]:
        if use:
            conditions.append({"name": name, "kind": kind, "source": src})

    n_cond = len(conditions)
    n_blocks = int(math.ceil(n_cond / float(ROWS_PER_BLOCK)))
    dosed = [c for c in conditions if c["kind"] != "untreated"]
    sourced = [c for c in conditions if c["source"] is not None]
    n_wells, n_dosed_wells = n_cond * reps, len(dosed) * reps
    last_column = FIRST_COLUMN - 1 + n_blocks * reps

    if last_column > len(cells.columns()):
        raise RuntimeError(
            "%d conditions x %d replicates need columns %d-%d; the plate has %d. "
            "Lower replicates or n_sirna, or drop a control."
            % (n_cond, reps, FIRST_COLUMN, last_column, len(cells.columns())))
    if PREP_FIRST_COLUMN - 1 + n_blocks > len(prep.columns()):
        raise RuntimeError("Too many conditions for the prep plate.")

    # Place each condition in order, down the rows: one prep well, and
    # `reps` destination wells side by side in a row.
    for c_i, c in enumerate(conditions):
        block, row = divmod(c_i, ROWS_PER_BLOCK)
        first = FIRST_COLUMN - 1 + block * reps
        c["number"] = c_i + 1
        c["dests"] = [cells.rows()[row][first + k] for k in range(reps)]
        c["prep"] = (None if c["kind"] == "untreated"
                     else prep.rows()[row][PREP_FIRST_COLUMN - 1 + block])
    exchange_wells = [w for c in conditions for w in c["dests"]]

    # ---- Volumes ------------------------------------------------------------
    # Each complex = siRNA arm + lipid arm, each half the dose.
    arm_per_well = p.dose_ul / 2.0
    complex_ul = round(p.dose_ul * reps * EXCESS + PREP_DEAD, 1)
    arm_ul = round(complex_ul / 2.0, 1)
    sirna_draw = round(arm_ul * (p.sirna_ul / arm_per_well), 2)
    optimem_in_arm = round(arm_ul - sirna_draw, 2)

    mix_total = round(arm_ul * len(dosed) * EXCESS + TUBE_DEAD, 1)
    reagent_neat = round(mix_total * (p.reagent_ul / arm_per_well), 2)
    optimem_in_mix = round(mix_total - reagent_neat, 2)

    # A large master mix borrows unused siRNA positions, from the end.
    tubes_wanted = max(1, int(math.ceil(mix_total / MIX_SPLIT_THRESHOLD)))
    spare = SIRNA_POSITIONS[p.n_sirna:]
    mix_tubes = [TUBE_MIX] + (list(spare[-(tubes_wanted - 1):])
                              if tubes_wanted > 1 else [])
    per_mix_tube = round(mix_total / len(mix_tubes), 1)

    # Medium change: what REMOVE_Z leaves behind is set by the floor area.
    residual_ul = round(REMOVE_Z * cells_area, 1)
    remove_ul = round(max(0.0, p.arrival_ul - residual_ul), 1)
    topup_ul = round(p.well_target_ul - residual_ul, 1)

    n_reagent_only = sum(1 for c in conditions if c["kind"] == "reagent_only")
    optimem_total = round(optimem_in_arm * len(sourced)
                          + arm_ul * n_reagent_only + optimem_in_mix, 1)
    growth_total = round(max(0.0, topup_ul) * n_wells * EXCESS, 1)
    waste_total = round(remove_ul * n_wells, 1)

    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(reagent_neat + TUBE_DEAD, TUBE_LOAD_STEP)

    # Reservoir: how much to pour per channel.
    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        n = min(max(1, int(math.ceil(total / per_channel))), max(1, len(available)))
        return n, min(RESERVOIR_FILL_MAX, roundup(total / n + res_dead, 500))

    n_growth_ch, growth_load = channel_plan(growth_total, GROWTH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_total, OPTIMEM_CHANNELS)
    growth_used = GROWTH_CHANNELS[:n_growth_ch]
    optimem_used = OPTIMEM_CHANNELS[:n_optimem_ch]

    # ---- Liquid level in every vessel, used to aim the tip -------------------
    # Keyed by Well object, not name: several labware have a well called "A1".
    mix_wells = [tubes[t] for t in mix_tubes]
    growth_wells = [reservoir[ch] for ch in growth_used]
    optimem_wells = [reservoir[ch] for ch in optimem_used]
    for c in sourced:
        c["src"] = tubes[c["source"]]

    level = {tubes[TUBE_LIPO]: lipo_load, tubes[TUBE_WATER]: sirna_load}
    level.update({w: 0.0 for w in mix_wells})
    level.update({c["src"]: sirna_load for c in sourced if c["kind"] == "sirna"})
    level.update({w: growth_load for w in growth_wells})
    level.update({w: optimem_load for w in optimem_wells})
    level.update({c["prep"]: 0.0 for c in dosed})

    exchange_min = n_wells * SECONDS_PER_EXCHANGE_WELL / 60.0
    tips300 = 1 + len(mix_tubes) + len(dosed) + n_blocks * reps + 1
    tips20 = len(sourced) + 1 + len(dosed)

    # ---- Preflight: refuse a run that cannot work, before touching cells ----
    assigned = ([TUBE_LIPO, TUBE_WATER, TUBE_SCRAMBLED] + mix_tubes
                + [c["source"] for c in conditions if c["kind"] == "sirna"
                   and c["source"] != TUBE_SCRAMBLED])
    clash = sorted({x for x in assigned if assigned.count(x) > 1})
    res_clash = sorted(set(GROWTH_CHANNELS) & set(OPTIMEM_CHANNELS))
    want = p.sirna_ul * 5.0 / max(sirna_draw, 0.01)
    checks = [
        (not clash, "Tube position used twice: %s. Lower n_sirna."
         % ", ".join(clash)),
        (not res_clash, "Reservoir channel used for both liquids: %s."
         % ", ".join(res_clash)),
        (sirna_draw >= P20_MIN,
         "siRNA draw is %.2f uL, under the P20's %.1f uL floor. Fewer replicates "
         "make it worse; use a stock ~%.0fx weaker (about %.2f uL per well)."
         % (sirna_draw, P20_MIN, want / max(p.sirna_ul, 0.01), want)),
        (reagent_neat >= P20_MIN,
         "Neat Lipofectamine draw is %.2f uL, under the P20's floor. Run more "
         "conditions or replicates." % reagent_neat),
        (min(optimem_in_arm, arm_ul) >= P300_MIN,
         "An arm is %.1f uL, under the P300's %.0f uL floor. Raise replicates "
         "or the dose." % (min(optimem_in_arm, arm_ul), P300_MIN)),
        (p.sirna_ul < arm_per_well and p.reagent_ul < arm_per_well,
         "siRNA or Lipofectamine per well does not fit a %.2f uL arm."
         % arm_per_well),
        (complex_ul <= prep_max,
         "A complex is %.1f uL, over the %.0f uL prep well." % (complex_ul, prep_max)),
        (per_mix_tube <= TUBE_MAX,
         "Master mix needs %.0f uL per tube, over %.0f. Lower n_sirna to free a "
         "tube, or fewer replicates." % (per_mix_tube, TUBE_MAX)),
        (complex_ul / prep_area > SUBMERGE,
         "A complex is only %.2f mm deep in the prep well." % (complex_ul / prep_area)),
        (residual_ul < p.arrival_ul,
         "REMOVE_Z leaves %.0f uL, more than the %.0f uL the cells arrive in."
         % (residual_ul, p.arrival_ul)),
        (topup_ul >= P300_MIN,
         "Top-up is %.1f uL (REMOVE_Z leaves %.0f uL), under the P300's floor. "
         "Lower REMOVE_Z or raise medium left on cells." % (topup_ul, residual_ul)),
        (remove_ul >= P300_MIN,
         "Only %.1f uL would be removed per well, under the P300's floor."
         % remove_ul),
        (0.0 < REMOVE_Z <= cells_depth - 1.0,
         "REMOVE_Z is %.2f mm; the well is %.2f mm deep." % (REMOVE_Z, cells_depth)),
        (p.well_target_ul + p.dose_ul <= cells_max,
         "Medium plus dose is over the %.0f uL well." % cells_max),
        (waste_total <= WASTE_MAX,
         "%.1f mL to waste, over the trough." % (waste_total / 1000.0)),
        (growth_load - res_dead >= topup_ul,
         "A growth-medium channel cannot supply one %.1f uL top-up." % topup_ul),
        (growth_load / res_area <= res_ref.depth - 1.0,
         "Growth medium would overfill its channel."),
        (tips300 <= 96 * len(racks300),
         "Need %d P300 tips; add a slot to SLOTS_300_EXTRA." % tips300),
        (tips20 <= 96 * len(racks20),
         "Need %d P20 tips; add a slot to SLOTS_20_EXTRA." % tips20),
        (MEDIUM_CHANGE_FIRST or exchange_min <= p.incubation_min,
         "Medium change takes ~%.0f min, longer than the %d min incubation. "
         "Raise it or set MEDIUM_CHANGE_FIRST = True."
         % (exchange_min, p.incubation_min)),
    ]
    problems = [msg for ok, msg in checks if not ok]
    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- Bench sheet --------------------------------------------------------
    say("=" * 74)
    say("siRNA TRANSFECTION | %d conditions x %d = %d wells, %.1f uL dose"
        % (n_cond, reps, n_wells, p.dose_ul))
    say("LOAD tube rack (slot %d):" % SLOT_TUBES)
    say("  %s neat Lipofectamine, %.0f uL" % (TUBE_LIPO, lipo_load))
    for c in sourced:
        say("  %s %s, %.0f uL" % (c["source"], c["name"], sirna_load))
    say("  EMPTY (robot fills master mix): %s" % ", ".join(mix_tubes))
    say("LOAD reservoir (slot %d):" % SLOT_RESERVOIR)
    for ch in growth_used:
        say("  %s growth medium, %.0f uL" % (ch, growth_load))
    for ch in optimem_used:
        say("  %s Opti-MEM, %.0f uL" % (ch, optimem_load))
    say("EMPTY: waste (slot %d), prep plate (slot %d). Cells (slot %d) in %.0f uL."
        % (SLOT_WASTE, SLOT_PREP, SLOT_CELLS, p.arrival_ul))
    say("PLATE MAP (number = condition)")
    grid = {w.well_name: c["number"] for c in conditions for w in c["dests"]}
    say("     " + " ".join("%3d" % i for i in range(1, len(cells.columns()) + 1)))
    for r_i, row in enumerate(cells.rows()):
        say(("  %s  " % "ABCDEFGH"[r_i]
             + " ".join("%3s" % grid.get(w.well_name, ".") for w in row)).rstrip())
    for c in sorted(conditions, key=lambda c: c["number"]):
        say("  %2d %-15s prep %-4s -> %s"
            % (c["number"], c["name"], c["prep"].well_name if c["prep"] else "-",
               ", ".join(w.well_name for w in c["dests"])))
    say("Medium change: remove %.0f uL, leaves ~%.0f uL, top up %.1f uL."
        % (remove_ul, residual_ul, topup_ul))
    say("Tips: %d P20, %d P300." % (tips20, tips300))
    say("=" * 74)

    # ---- Helpers ------------------------------------------------------------
    def done(pip):
        pip.drop_tip()

    def wait(minutes, why):
        if minutes > 0:
            say("Waiting %.0f min: %s" % (minutes, why))
            protocol.delay(minutes=minutes)

    # Tip heights: SUBMERGE mm under the believed surface, never below MIN_Z.
    def cone_z(ul):          # 1.5 mL source tubes
        if ul <= 0:
            return MIN_Z
        surface = (EP_CONE_MM * (ul / EP_CONE_UL) ** (1.0 / 3.0) if ul <= EP_CONE_UL
                   else EP_CONE_MM + (ul - EP_CONE_UL) / EP_BARREL_UL_PER_MM)
        return max(MIN_Z, surface - SUBMERGE)

    def flat_z(ul, a):       # plate wells and reservoir channels
        return MIN_Z if ul <= 0 else max(MIN_Z, ul / a - SUBMERGE)

    prep_z = lambda ul: flat_z(ul, prep_area)
    res_z = lambda ul: flat_z(ul, res_area)
    floor_z = lambda ul: MIN_Z   # complexes are drawn from the floor

    def take(pip, w, volume, z, rate=ASPIRATE_RATE, touch=True):
        """Aspirate from a tracked well, then touch off the outside of the tip."""
        after = level[w] - volume
        if after < -0.05:
            raise RuntimeError("%s: asked for %.2f uL, %.2f left."
                               % (w.well_name, volume, level[w]))
        pip.aspirate(volume, w.bottom(z(after)), rate=rate)
        if touch:
            protocol.delay(seconds=1)
            pip.touch_tip(w, v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        level[w] = after

    def give(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Dispense under the surface it will have afterwards (no foaming)."""
        after = level[w] + volume
        pip.dispense(volume, w.bottom(z(after)), rate=rate, push_out=0)
        level[w] = after

    def split_equal(volume, cap):
        if volume <= 0:
            return []
        n = max(1, int(math.ceil(volume / cap)))
        return [volume / n] * n

    def bulk(pip, dest, volume, pool):
        """Reservoir to well, released below the rim without touching liquid,
        so one tip can serve many wells."""
        for this in split_equal(volume, P300_CAP):
            src = next((w for w in pool if level[w] - res_dead >= this - 0.05), None)
            if src is None:
                raise RuntimeError("Reservoir ran out; pour more.")
            take(pip, src, this, res_z, rate=BULK_RATE, touch=False)
            pip.dispense(this, dest.top(DISPENSE_FROM_TOP), rate=BULK_RATE)
            pip.blow_out(dest.top(DISPENSE_FROM_TOP))
            if dest in level:
                level[dest] += this

    def take_mix(pip, volume):
        src = next((w for w in mix_wells if level[w] >= volume - 0.05), None)
        if src is None:
            raise RuntimeError("Master mix ran short; raise EXCESS.")
        take(pip, src, volume, cone_z)

    def mix_well(pip, w, z, pre_complex):
        """Draw from the floor, return under the surface. Complexes get fewer
        strokes, since every pass is shear."""
        vol = level[w]
        stroke = min(vol * 0.5, (pip.max_volume - 0.5) * 0.8)
        if stroke < 1.0:
            return
        passes, cap = ((MIX_PASSES_MIX, MIX_REPS_MAX_MIX) if pre_complex
                       else (MIX_PASSES_CPLX, MIX_REPS_MAX_CPLX))
        for _ in range(min(cap, max(MIX_REPS_MIN, int(math.ceil(passes * vol / stroke))))):
            pip.aspirate(stroke, w.bottom(MIN_Z), rate=GENTLE_RATE)
            pip.dispense(stroke, w.bottom(z(level[w])), rate=GENTLE_RATE, push_out=0)

    def change_medium():
        """Spent medium to waste (one tip per column), then fresh medium in
        (one clean tip). The two tips never meet."""
        wanted = {w.well_name for w in exchange_wells}
        for col in range(FIRST_COLUMN - 1, last_column):
            p300.pick_up_tip()
            for w in cells.columns()[col]:
                if w.well_name not in wanted:
                    continue
                for this in split_equal(remove_ul, P300_CAP):
                    p300.aspirate(this, w.bottom(REMOVE_Z), rate=ASPIRATE_RATE)
                    p300.dispense(this, waste["A1"].top(-5.0), rate=BULK_RATE)
                    p300.blow_out(waste["A1"].top(-5.0))
            done(p300)
        p300.pick_up_tip()
        for w in exchange_wells:
            bulk(p300, w, topup_ul, growth_wells)
        done(p300)

    # ---- 0. Medium change first (optional) ----------------------------------
    if MEDIUM_CHANGE_FIRST:
        say(">> 0. Medium change")
        change_medium()

    # ---- 1. Opti-MEM into prep wells and master-mix tube(s), one tip --------
    say(">> 1. Opti-MEM")
    p300.pick_up_tip()
    for c in dosed:
        # reagent-only gets Opti-MEM in place of siRNA, so volumes still match
        bulk(p300, c["prep"],
             arm_ul if c["kind"] == "reagent_only" else optimem_in_arm,
             optimem_wells)
    for w in mix_wells:
        bulk(p300, w, optimem_in_mix / len(mix_wells), optimem_wells)
    done(p300)

    # ---- 2. siRNA / scrambled / water into prep wells, fresh tip each -------
    say(">> 2. siRNA, %.2f uL each" % sirna_draw)
    for c in sourced:
        w = c["prep"]
        p20.pick_up_tip()
        take(p20, c["src"], sirna_draw, cone_z)
        give(p20, w, sirna_draw, prep_z)
        if p.mix_sirna:
            p20.mix(2, min(P20_CAP, level[w] * 0.4), w.bottom(MIN_Z),
                    rate=ASPIRATE_RATE)
        p20.blow_out(w.top(DISPENSE_FROM_TOP))
        done(p20)

    # ---- 3. Lipid master mix, then stand ------------------------------------
    say(">> 3. Master mix: %.2f uL Lipofectamine" % reagent_neat)
    lipo = tubes[TUBE_LIPO]
    p20.pick_up_tip()
    for w in mix_wells:
        for this in split_equal(reagent_neat / len(mix_wells), P20_CAP):
            z = cone_z(level[lipo] - this)   # pre-wet the tip, net zero
            p20.aspirate(this, lipo.bottom(z), rate=ASPIRATE_RATE)
            p20.dispense(this, lipo.bottom(z + 1.0), rate=ASPIRATE_RATE)
            take(p20, lipo, this, cone_z)
            give(p20, w, this, cone_z)
    done(p20)
    for w in mix_wells:
        p300.pick_up_tip()
        mix_well(p300, w, cone_z, pre_complex=True)
        done(p300)
    wait(p.stand_min, "diluted Lipofectamine standing")

    # ---- 4. Master mix into every prep well, one tip per condition ----------
    say(">> 4. Combining")
    for c in dosed:
        p300.pick_up_tip()
        for this in split_equal(arm_ul, P300_CAP):
            take_mix(p300, this)
            give(p300, c["prep"], this, prep_z)
        mix_well(p300, c["prep"], prep_z, pre_complex=False)
        done(p300)

    # ---- 5. Incubation (medium change inside it by default) -----------------
    if MEDIUM_CHANGE_FIRST:
        wait(p.incubation_min, "complex formation")
    else:
        say(">> 5. Incubation, with the medium change inside it")
        change_medium()
        wait(max(0.0, p.incubation_min - exchange_min), "rest of the incubation")

    # ---- 6. Delivery: one aspiration from the floor, one drop above rim -----
    say(">> 6. Delivering %.1f uL to %d wells" % (p.dose_ul, n_dosed_wells))
    for c in dosed:
        p20.pick_up_tip()
        for w in c["dests"]:
            take(p20, c["prep"], p.dose_ul, floor_z)
            p20.dispense(p.dose_ul, w.top(DELIVER_Z_FROM_TOP), rate=BULK_RATE)
            p20.blow_out(w.top(DELIVER_Z_FROM_TOP))
        done(p20)
    say("DONE: %d wells, %d dosed, %d untransfected."
        % (n_wells, n_dosed_wells, n_wells - n_dosed_wells))

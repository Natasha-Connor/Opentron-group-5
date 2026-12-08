# siRNA transfection, 96-well. The client's 12-well protocol scaled down by
# ten. Each prep well is made BATCH_WELLS wells' worth at a time, because a
# single well's siRNA would be 0.2 uL and no pipette can meter that.
# Heights are mm; 'bottom' is up from a well's floor, 'top' is from its rim.
import math
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "siRNA transfection, 96-well high throughput",
    "author": "Team 5, MRes SSB 2026",
}

# ---- Labware and pipettes --------------------------------------------
CELL_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
PREP_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
RESERVOIR = "4ti0131_12_reservoir_21000ul"
TIPS_20, TIPS_300 = "opentrons_96_tiprack_20ul", "opentrons_96_tiprack_300ul"
# 20 siRNAs x 4 replicates is 110 P20 tips, so a second rack is needed.
TIPS_20_SLOT_2 = 9

TEMP_MODULE = "temperature module gen2"
TUBE_RACK = "opentrons_24_aluminumblock_nest_1.5ml_screwcap"
TUBE_SLOT = 7
RT_RACK = "e14151500starlab_24_tuberack_1500ul"
RT_SLOT = 8

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Where each liquid sits (slot 7 chilled, slot 8 ambient) ---------
SIRNA_POSITIONS = ["A1", "A2", "A3", "A4", "A5", "A6",
                   "B1", "B2", "B3", "B4", "B5", "B6",
                   "C1", "C2", "C3", "C4", "C5", "C6",
                   "D1", "D2"]
TUBE_SCRAMBLED = "D6"

TUBE_LIPO = "A1"
# Lipid master mix: positions reserved, the run fills only what it needs.
TUBE_MIX_POSITIONS = ["A2", "A4", "A5", "A6"]

GROWTH_CHANNELS, OPTIMEM_CHANNELS = ["A1", "A2"], ["A12", "A11"]

# Waste spread over six channels: one channel taking it all would fill up
# to where the tip dispenses.
WASTE_CHANNELS = ["A%d" % i for i in range(1, 7)]

FIRST_COLUMN, PREP_FIRST_COLUMN, ROWS_PER_BLOCK = 1, 1, 8

# ---- Heights (mm). The first four sit near cells or a hard surface: jog
# them before changing. ------------------------------------------------
REMOVE_Z = 1.0
PREP_FLOOR_Z = 2.0
# 2 uL in an empty well beads up instead of spreading, so there is no
# surface to aim under; this lays it on the floor instead. Dispense only.
DRY_FLOOR_Z = 0.8
# The step-1 mix draws from here, where the siRNA landed.
MIX_PREP_Z = 1.0
# A 1.5 mL tube is conical, but its definition calls it a plain cylinder,
# so bottom(1) is 1 mm above the cone's APEX, where the bore is narrower
# than a P300 tip - which is how tips got bent. Hence two floors.
TUBE_FLOOR_Z_P20 = 1.0
TUBE_FLOOR_Z = 1.0
MIN_Z = 2.0
SUBMERGE = 2.0
DISPENSE_FROM_TOP = -2.0
DELIVER_Z = 5.0
RESERVOIR_MIN_DEPTH = 3.0

# Measured from the deck, not a well. The OT-2 does not check what is
# between start and finish, and the slot-7 block reaches 129.4 mm while
# everything else is under 32 mm. 140 clears it; 147 is the API's ceiling.
SAFE_Z = 140.0

# ---- Volumes (uL). At x10 these are the client's own 12-well numbers:
# 2 uL siRNA into 100 uL Opti-MEM, 2 uL lipid into 100, 204 uL complex. -
BATCH_WELLS = 10
OPTIMEM_PER_WELL = 10.0
SIRNA_PER_WELL = 0.2
REAGENT_PER_WELL = 0.2
DOSE_UL = 20.0
ARRIVAL_UL = 100.0
# Off and back on, per well, so the well returns to its starting volume.
# REMOVE_Z sets the ceiling, not the pipette: a cell well's floor is ~37
# mm2, so at 1 mm about 37 of the 100 uL is out of reach and 63 uL is the
# absolute most that can come off. More passes do not help - the FINAL
# surface is what must stay above the tip. 55 leaves ~0.2 mm of margin.
# For a bigger exchange lower REMOVE_Z: ~74 uL at 0.7 mm, ~81 at 0.5.
EXCHANGE_UL = 55.0

EXCESS = 1.15
TUBE_DEAD = 15.0
# A flat plate's stated volume is a convention: the Costar 3370 is called
# 200 uL but is 10.67 mm deep, ~340 uL to the brim. Work from the depth.
PREP_FILL_FRACTION = 0.8
RESERVOIR_DEAD = 500.0
RESERVOIR_FILL_MAX = 14000.0
WASTE_FILL_MAX = 2500.0
TUBE_LOAD_STEP = 5.0

P20_MIN, P20_CAP = 1.0, 19.5
P300_MIN, P300_CAP = 20.0, 299.5

# ---- Speeds. A `rate` multiplies the pipette's OWN default, and the two
# differ: P20 7.56 uL/s, P300 92.86 uL/s (12.3x). So one multiplier is two
# speeds. Where a real speed is wanted, set uL/s and let rate_for convert.
ASPIRATE_RATE = 0.4
BULK_RATE = 1.0
DISPENSE_RATE = 0.5
PREP_RATE = 0.8
TOUCH_SPEED = 20


# The three-stroke mix, for both the step-1 arms and the step-3 master
# mix, set either side of the P300's 92.86 default. Nothing is shear-
# sensitive until lipid meets siRNA, so the ceiling is the vessel: too
# fast throws liquid up the wall and foams it. The API does NOT clamp -
# it accepts 600 uL/s - so 120 is the top of the sensible range, not a
# limit. Watch the master-mix tube, which fills to ~95% of 1.5 mL.
MIX_FAST_N, MIX_FAST_ULS = 2, 120.0
MIX_SLOW_N, MIX_SLOW_ULS = 1, 60.0
# Step 4 is the one mix where siRNA and lipid have already met, so its fast
# strokes are held at about the P300's own default rather than above it.
MIX_COMPLEX_FAST_ULS = 90.0
SIRNA_PUSH_OUT = 1.0

# Conditions carried through step 1 together. The siRNA waits in a dry
# well for its Opti-MEM, so small groups keep that wait to ~1 min. Costs
# no tips: each condition needs its own P20 and P300 tip either way.
INTERLEAVE_N = 2

TEMP_C = 10

# ---- PART 2: the form shown in the Opentrons App before each run -----
def add_parameters(parameters):
    parameters.add_int(variable_name="n_sirna", display_name="Number of siRNAs",
                       description="Targeting siRNAs, loaded A1 onward",
                       default=12, minimum=1, maximum=len(SIRNA_POSITIONS))
    parameters.add_int(variable_name="replicates",
                       display_name="Replicate wells per condition",
                       description="Cell wells per condition. The batch is "
                                   "fixed, so this does not change the draws",
                       default=3, minimum=1, maximum=4)
    parameters.add_int(variable_name="stand_min",
                       display_name="Lipid stand time (min)",
                       default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(variable_name="incubation_min",
                       display_name="Complex incubation (min)",
                       default=20, minimum=1, maximum=60, unit="min")
    parameters.add_bool(variable_name="do_medium_change",
                        display_name="Change the medium first",
                        description="Fresh medium before dosing, always at the "
                                    "start of the run",
                        default=True)
    for var, name, desc in [
            ("use_scrambled", "Scrambled control", None),
            ("use_reagent_only", "Reagent-only control", None),
            ("use_untreated", "Untransfected control",
             "Medium change only. No lipid, no siRNA.")]:
        parameters.add_bool(variable_name=var, display_name=name,
                            description=desc, default=True)

def run(protocol: protocol_api.ProtocolContext):
    p = protocol.params
    reps = p.replicates
    say = protocol.comment

    # ---- PART 3: deck ------------------------------------------------
    #  10 -          11 -            12 trash
    #   7 siRNA      8 tubes RT       9 P20 tips 2
    #   4 waste      5 reservoir      6 P300 tips
    #   1 cells      2 prep           3 P20 tips
    # Waste sits directly above the cells: spent medium travels one slot.
    cells = protocol.load_labware(CELL_PLATE, 1)
    prep = protocol.load_labware(PREP_PLATE, 2)
    rack20 = protocol.load_labware(TIPS_20, 3)
    rack20b = protocol.load_labware(TIPS_20, TIPS_20_SLOT_2)
    waste = protocol.load_labware(RESERVOIR, 4)
    reservoir = protocol.load_labware(RESERVOIR, 5)
    rack300 = protocol.load_labware(TIPS_300, 6)
    module = protocol.load_module(TEMP_MODULE, TUBE_SLOT)
    chilled = module.load_labware(TUBE_RACK)
    module.set_temperature(TEMP_C)
    rt = protocol.load_labware(RT_RACK, RT_SLOT)
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=[rack300])
    p20 = protocol.load_instrument(P20, P20_MOUNT,
                                   tip_racks=[rack20, rack20b])

    default_uls = {p20.mount: p20.flow_rate.aspirate,
                   p300.mount: p300.flow_rate.aspirate}

    def rate_for(pip, uL_per_s):
        """The `rate` multiplier that makes `pip` move at uL_per_s."""
        return uL_per_s / default_uls[pip.mount]

    waste_wells = [waste[ch] for ch in WASTE_CHANNELS]
    try:
        trash_well = protocol.fixed_trash.wells()[0]
    except (AttributeError, IndexError):
        trash_well = None

    def area(w):
        """Floor area of a well, read from the labware definition."""
        if getattr(w, "diameter", None):
            return math.pi * (w.diameter / 2.0) ** 2
        return w.length * w.width

    cells_area = area(cells["A1"])
    prep_area = area(prep["A1"])
    res_area = area(reservoir[GROWTH_CHANNELS[0]])
    tube_max = min(chilled["A1"].max_volume, rt["A1"].max_volume)

    conditions = [{"name": "siRNA-%02d" % (i + 1), "kind": "sirna",
                   "source": SIRNA_POSITIONS[i], "cold": True}
                  for i in range(p.n_sirna)]
    for use, name, kind, src, cold in [
            (p.use_scrambled, "scrambled", "sirna", TUBE_SCRAMBLED, True),
            (p.use_reagent_only, "reagent-only", "reagent_only", None, False),
            (p.use_untreated, "untransfected", "untreated", None, False)]:
        if use:
            conditions.append({"name": name, "kind": kind, "source": src,
                               "cold": cold})

    n_cond = len(conditions)
    dosed = [c for c in conditions if c["kind"] != "untreated"]
    sourced = [c for c in conditions if c["source"] is not None]
    n_wells, n_dosed_wells = n_cond * reps, len(dosed) * reps
    n_cols, n_rows = len(cells.columns()), len(cells.rows())

    one_per_column = n_cond <= n_cols and reps <= n_rows
    if one_per_column:
        start = FIRST_COLUMN - 1 if FIRST_COLUMN - 1 + n_cond <= n_cols else 0
        for c_i, c in enumerate(conditions):
            c["number"] = c_i + 1
            c["dests"] = [cells.rows()[r][start + c_i] for r in range(reps)]
            c["prep"] = (None if c["kind"] == "untreated"
                         else prep.rows()[0][c_i])
    else:
        n_blocks = int(math.ceil(n_cond / float(ROWS_PER_BLOCK)))
        last_column = FIRST_COLUMN - 1 + n_blocks * reps
        if last_column > n_cols:
            raise RuntimeError(
                "%d conditions x %d replicates need columns %d-%d; the plate "
                "has %d. Lower replicates or n_sirna, or drop a control."
                % (n_cond, reps, FIRST_COLUMN, last_column, n_cols))
        if PREP_FIRST_COLUMN - 1 + n_blocks > len(prep.columns()):
            raise RuntimeError("Too many conditions for the prep plate.")
        for c_i, c in enumerate(conditions):
            block, row = divmod(c_i, ROWS_PER_BLOCK)
            first = FIRST_COLUMN - 1 + block * reps
            c["number"] = c_i + 1
            c["dests"] = [cells.rows()[row][first + k] for k in range(reps)]
            c["prep"] = (None if c["kind"] == "untreated"
                         else prep.rows()[row][PREP_FIRST_COLUMN - 1 + block])

    cols_in_use = {}
    for c in conditions:
        for w in c["dests"]:
            cols_in_use.setdefault(int(w.well_name[1:]) - 1, []).append(w)

    # ---- PART 4: plan. Nothing moves yet. ----------------------------
    arm_per_well = SIRNA_PER_WELL + OPTIMEM_PER_WELL
    arm_ul = round(arm_per_well * BATCH_WELLS, 1)
    complex_ul = round(arm_ul * 2.0, 1)

    sirna_draw = round(SIRNA_PER_WELL * BATCH_WELLS, 2)
    optimem_in_arm = round(arm_ul - sirna_draw, 2)
    reagent_arm = round(REAGENT_PER_WELL * BATCH_WELLS, 2)

    mix_stroke = round(min(P300_CAP,
                           max(0.0, arm_ul - MIX_PREP_Z * prep_area) * 0.8), 1)

    min_prep_depth = PREP_FLOOR_Z + 0.5
    final_prep_ul = round(complex_ul - DOSE_UL * reps, 1)

    prep_max = round(prep_area * prep["A1"].depth * PREP_FILL_FRACTION, 1)

    per_mix_tube = max(1, int((tube_max - TUBE_DEAD) // (arm_ul * EXCESS)))
    n_mix_tubes = int(math.ceil(len(dosed) / float(per_mix_tube)))
    mix_tubes = [rt[n] for n in
                 TUBE_MIX_POSITIONS[:max(1, min(n_mix_tubes,
                                                len(TUBE_MIX_POSITIONS)))]]
    for i, c in enumerate(dosed):
        c["mix"] = mix_tubes[min(i // per_mix_tube, len(mix_tubes) - 1)]
    mix_served = [sum(1 for c in dosed if c["mix"] is t) for t in mix_tubes]
    mix_fill = [round(arm_ul * k * EXCESS + TUBE_DEAD, 1) for k in mix_served]
    mix_reagent = [round(v * (reagent_arm / arm_ul), 2) for v in mix_fill]
    mix_optimem = [round(v - r, 2) for v, r in zip(mix_fill, mix_reagent)]
    mix_total = round(sum(mix_fill), 1)
    reagent_neat = round(sum(mix_reagent), 2)
    optimem_in_mix = round(sum(mix_optimem), 2)

    residual_ul = round(REMOVE_Z * cells_area, 1)
    remove_ul = EXCHANGE_UL
    topup_ul = EXCHANGE_UL

    n_reagent_only = sum(1 for c in conditions if c["kind"] == "reagent_only")
    optimem_total = round(optimem_in_arm * len(sourced)
                          + arm_ul * n_reagent_only + optimem_in_mix, 1)
    growth_total = (round(max(0.0, topup_ul) * n_wells * EXCESS, 1)
                    if p.do_medium_change else 0.0)
    waste_total = round(remove_ul * n_wells, 1) if p.do_medium_change else 0.0

    final_well_ul = ARRIVAL_UL + DOSE_UL

    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(reagent_neat + TUBE_DEAD, TUBE_LOAD_STEP)

    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        """Channels a liquid needs, and how much to pour into each."""
        n = min(max(1, int(math.ceil(total / per_channel))), max(1, len(available)))
        return n, min(RESERVOIR_FILL_MAX, roundup(total / n + res_dead, 500))

    n_growth_ch, growth_load = channel_plan(growth_total, GROWTH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_total, OPTIMEM_CHANNELS)
    growth_wells = [reservoir[ch] for ch in GROWTH_CHANNELS[:n_growth_ch]]
    optimem_wells = [reservoir[ch] for ch in OPTIMEM_CHANNELS[:n_optimem_ch]]
    topups_available = (n_growth_ch * int((growth_load - res_dead + 0.05) // topup_ul)
                        if topup_ul > 0 else n_wells)
    n_waste_ch = min(len(waste_wells),
                     max(1, int(math.ceil(waste_total / WASTE_FILL_MAX))))

    lipo_tube = rt[TUBE_LIPO]
    for c in sourced:
        c["rack"] = chilled if c["cold"] else rt
        c["slot"] = TUBE_SLOT if c["cold"] else RT_SLOT
        c["src"] = c["rack"][c["source"]]

    # The robot cannot see liquid: it tracks what it put in each vessel and
    # aims from that. Keyed by the well, not its name - four labware have an
    # A1.
    level = {lipo_tube: lipo_load}
    level.update({t: 0.0 for t in mix_tubes})
    level.update({c["src"]: sirna_load for c in sourced if c["kind"] == "sirna"})
    level.update({w: growth_load for w in growth_wells})
    level.update({w: optimem_load for w in optimem_wells})
    level.update({c["prep"]: 0.0 for c in dosed})
    level.update({w: 0.0 for w in waste_wells})

    # A fresh tip for every transfer. A tip that has dispensed once is wetted
    # and delivers slightly more than a dry one, so with no pre-wetting step
    # this is the ONLY thing holding the wells to each other. Do not
    # economise: the P300 tip that mixes an arm has been in that siRNA.
    n_tips300 = ((2 * len(cols_in_use) if p.do_medium_change else 0)
                 + 2 * len(dosed) + 2)
    n_tips20 = len(sourced) + 1 + n_dosed_wells

    fold_weaker = 5.0 / max(sirna_draw, 0.01)
    # ---- PART 5: preflight. Refuse a run that cannot work, before the
    # robot touches cells. ---------------------------------------------
    checks = [
        (sirna_draw >= P20_MIN,
         "siRNA draw is %.2f uL, under the P20's %.1f uL minimum. Raise "
         "BATCH_WELLS, or use a stock ~%.0fx weaker (%.2f uL per well)."
         % (sirna_draw, P20_MIN, fold_weaker, SIRNA_PER_WELL * fold_weaker)),
        (reagent_neat >= P20_MIN,
         "Lipofectamine draw is %.2f uL, under the P20's minimum. Run more "
         "conditions or replicates." % reagent_neat),
        (min(optimem_in_arm, arm_ul) >= P300_MIN,
         "The P300 would meter %.1f uL, under its %.0f uL minimum. Raise "
         "replicates or the dose." % (min(optimem_in_arm, arm_ul), P300_MIN)),
        (not p.do_medium_change or EXCHANGE_UL >= P300_MIN,
         "The exchange is %.1f uL, under the P300's %.0f uL minimum."
         % (EXCHANGE_UL, P300_MIN)),
        (SIRNA_PER_WELL < arm_per_well and REAGENT_PER_WELL < arm_per_well,
         "siRNA or Lipofectamine per well does not fit a %.2f uL arm."
         % arm_per_well),
        (sirna_draw <= P20_CAP,
         "siRNA draw is %.2f uL, over the P20's %.1f uL. Lower siRNA per well "
         "or BATCH_WELLS." % (sirna_draw, P20_CAP)),
        (complex_ul <= prep_max,
         "A complex is %.1f uL. A prep well is %.2f mm deep, so %.0f uL is the "
         "most this run will put in it (%.0f%% of the brim). Lower BATCH_WELLS."
         % (complex_ul, prep["A1"].depth, prep_max, PREP_FILL_FRACTION * 100)),
        (final_prep_ul / prep_area >= min_prep_depth,
         "After %d dose(s) a prep well holds %.1f uL, standing %.2f mm deep, "
         "but the tip draws at %.2f mm and needs %.2f mm. Raise BATCH_WELLS "
         "above %d, or use a V-bottom prep plate."
         % (reps, final_prep_ul, final_prep_ul / prep_area, PREP_FLOOR_Z,
            min_prep_depth,
            int(math.ceil((min_prep_depth * prep_area + DOSE_UL * reps)
                          / (2.0 * arm_per_well))))),
        (0.0 < DRY_FLOOR_Z < PREP_FLOOR_Z,
         "DRY_FLOOR_Z is %.2f mm. It must be above the floor and below "
         "PREP_FLOOR_Z (%.2f mm): it is where a 2 uL drop is laid into an empty "
         "well, so it has to be lower than any draw, but not zero."
         % (DRY_FLOOR_Z, PREP_FLOOR_Z)),
        (mix_stroke >= P300_MIN,
         "The step-1 mix stroke works out at %.1f uL, under the P300's %.0f uL "
         "minimum, so the arm would never be mixed. Lower MIX_PREP_Z below "
         "%.2f mm, or raise BATCH_WELLS."
         % (mix_stroke, P300_MIN,
            (arm_ul - P300_MIN / 0.8) / max(prep_area, 0.01))),
        (MIX_PREP_Z + 0.5 <= arm_ul / prep_area,
         "A full arm is %.1f uL, standing %.2f mm, but the step-1 mix draws at "
         "%.2f mm. Lower MIX_PREP_Z."
         % (arm_ul, arm_ul / prep_area, MIX_PREP_Z)),
        (n_mix_tubes <= len(TUBE_MIX_POSITIONS),
         "The master mix needs %d tubes of %.0f uL; TUBE_MIX_POSITIONS lists "
         "%d. Add positions, or lower BATCH_WELLS."
         % (n_mix_tubes, tube_max, len(TUBE_MIX_POSITIONS))),
        (not mix_fill or max(mix_fill) <= tube_max,
         "A master-mix tube would hold %.0f uL, over the %.0f uL tube."
         % (max(mix_fill or [0]), tube_max)),
        (max(sirna_load, lipo_load) <= tube_max,
         "A source tube would need more than %.0f uL." % tube_max),
        (0.0 < TUBE_FLOOR_Z_P20 <= TUBE_FLOOR_Z
         < min(chilled["A1"].depth, rt["A1"].depth),
         "Tube floors are %.2f mm (P20) and %.2f mm (P300). Both must be above "
         "the floor and below the %.2f mm rim, and the P300's cannot be the "
         "lower of the two - it is the wider tip and fouls the cone first."
         % (TUBE_FLOOR_Z_P20, TUBE_FLOOR_Z,
            min(chilled["A1"].depth, rt["A1"].depth))),
        (not p.do_medium_change or ARRIVAL_UL - EXCHANGE_UL >= residual_ul,
         "Removing %.0f uL drops the surface to %.0f uL, but REMOVE_Z of %.2f mm "
         "holds %.1f uL out of the tip's reach, so the tip would draw air and "
         "less than %.0f uL would come off. Lower REMOVE_Z below %.2f mm, or "
         "lower EXCHANGE_UL to %.0f uL."
         % (EXCHANGE_UL, ARRIVAL_UL - EXCHANGE_UL, REMOVE_Z, residual_ul,
            EXCHANGE_UL, (ARRIVAL_UL - EXCHANGE_UL) / cells_area,
            ARRIVAL_UL - residual_ul)),
        (DELIVER_Z > final_well_ul / cells_area,
         "The dose is released at %.1f mm but a dosed well stands %.2f mm deep, "
         "so the tip would sit in the liquid. Raise DELIVER_Z above %.2f mm."
         % (DELIVER_Z, final_well_ul / cells_area, final_well_ul / cells_area)),
        (DELIVER_Z < cells["A1"].depth,
         "DELIVER_Z of %.1f mm is above the %.2f mm rim of a cell well."
         % (DELIVER_Z, cells["A1"].depth)),
        (final_well_ul <= cells["A1"].max_volume,
         "%.0f uL on the cells plus a %.0f uL dose is over the %.0f uL well."
         % (final_well_ul - DOSE_UL, DOSE_UL, cells["A1"].max_volume)),
        (not p.do_medium_change or topups_available >= n_wells,
         "Growth medium runs out: the reservoir holds %d top-ups, the run "
         "needs %d. Use fewer wells or less medium on the cells."
         % (topups_available, n_wells)),
        (waste_total <= len(waste_wells) * min(WASTE_FILL_MAX,
                                               waste_wells[0].max_volume),
         "The run sends %.1f mL to waste across %d channel(s) capped at "
         "%.1f mL each. Add channels to WASTE_CHANNELS."
         % (waste_total / 1000.0, len(waste_wells),
            min(WASTE_FILL_MAX, waste_wells[0].max_volume) / 1000.0)),
        (n_tips300 <= 96 * len(p300.tip_racks),
         "Need %d P300 tips; %d rack(s) on the deck hold %d."
         % (n_tips300, len(p300.tip_racks), 96 * len(p300.tip_racks))),
        (n_tips20 <= 96 * len(p20.tip_racks),
         "Need %d P20 tips; %d rack(s) on the deck hold %d."
         % (n_tips20, len(p20.tip_racks), 96 * len(p20.tip_racks))),
    ]
    problems = [msg for ok, msg in checks if not ok]
    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- PART 6: bench sheet. Every position carries its slot, because
    # four labware here have a well called A1. --------------------------
    say("=" * 70)
    say("%d conditions x %d replicate(s) = %d wells, %.1f uL dose%s"
        % (n_cond, reps, n_wells, DOSE_UL,
           "  [siRNA block at %d C]" % TEMP_C))
    say("LOAD, CHILLED block slot %d  (on the Temperature Module, %d C)"
        % (TUBE_SLOT, TEMP_C))
    for c in sourced:
        if c["cold"]:
            say("  S%d:%-3s %s, %.0f uL" % (c["slot"], c["source"], c["name"],
                                            sirna_load))
    say("LOAD, ROOM-TEMPERATURE rack slot %d  (Lipofectamine is never chilled)"
        % RT_SLOT)
    say("  S%d:%-3s neat Lipofectamine, %.0f uL" % (RT_SLOT, TUBE_LIPO, lipo_load))
    for c in sourced:
        if not c["cold"]:
            say("  S%d:%-3s %s, %.0f uL" % (c["slot"], c["source"], c["name"],
                                            sirna_load))
    for i, t in enumerate(mix_tubes):
        say("  S%d:%-3s LEAVE EMPTY, robot fills it: master mix %d of %d, "
            "%.0f uL for %d condition(s)"
            % (RT_SLOT, t.well_name, i + 1, len(mix_tubes), mix_fill[i],
               mix_served[i]))
    say("LOAD, reservoir slot 5")
    if p.do_medium_change:
        for w in growth_wells:
            say("  S5:%-4s growth medium, %.0f uL" % (w.well_name, growth_load))
    for w in optimem_wells:
        say("  S5:%-4s Opti-MEM, %.0f uL" % (w.well_name, optimem_load))
    if p.do_medium_change:
        say("EMPTY: waste S4 channels %s (%.1f mL total), prep plate S2."
            % ("/".join(WASTE_CHANNELS[:n_waste_ch]), waste_total / 1000.0))
    else:
        say("EMPTY: prep plate S2. No medium change, so nothing to waste.")
    say("       Cells S1 arrive in %.0f uL." % ARRIVAL_UL)
    say("PLATE MAP, slot 1  (number = condition, . = unused)")
    grid = {w.well_name: c["number"] for c in conditions for w in c["dests"]}
    say("     " + " ".join("%3d" % i for i in range(1, n_cols + 1)))
    for r_i, row in enumerate(cells.rows()):
        say(("  %s  " % "ABCDEFGH"[r_i]
             + " ".join("%3s" % grid.get(w.well_name, ".") for w in row)).rstrip())
    for c in conditions:
        say("  %2d %-15s prep %-4s -> %s"
            % (c["number"], c["name"],
               c["prep"].well_name if c["prep"] else "-",
               ", ".join(w.well_name for w in c["dests"])))
    if p.do_medium_change:
        say("Medium change: %.0f uL off and %.0f uL fresh back, per well, column "
            "by column. Surface falls to %.0f uL; REMOVE_Z holds ~%.0f uL below "
            "the tip, so it stays in liquid throughout."
            % (remove_ul, topup_ul, ARRIVAL_UL - EXCHANGE_UL, residual_ul))
    else:
        say("Medium change: OFF. Cells keep the %.0f uL they arrive in."
            % ARRIVAL_UL)
    say("Each dosed well ends at %.0f uL." % final_well_ul)
    say("Batch x%d: %.1f uL per arm (%.2f uL siRNA + %.1f uL Opti-MEM), "
        "%.1f uL complex per prep well, cap %.0f uL."
        % (BATCH_WELLS, arm_ul, sirna_draw, optimem_in_arm, complex_ul, prep_max))
    say("          %.1f uL left after %d dose(s), standing %.2f mm."
        % (final_prep_ul, reps, final_prep_ul / prep_area))
    say("PREP PLATE ORDER: siRNA FIRST, into the dry well at %.2f mm, then "
        "%.1f uL Opti-MEM on top of it." % (DRY_FLOOR_Z, optimem_in_arm))
    say("          %d condition(s) at a time (%d group(s)), so no siRNA drop "
        "waits long in a dry well."
        % (INTERLEAVE_N,
           int(math.ceil(len(dosed) / float(INTERLEAVE_N))) if dosed else 0))
    say("          Mixed %d x %.1f uL at %.0f uL/s, then %d x %.1f uL at "
        "%.0f uL/s, drawing at %.2f mm, by the SAME P300 tip that poured that "
        "well's Opti-MEM. Fresh tip for every well."
        % (MIX_FAST_N, mix_stroke, MIX_FAST_ULS,
           MIX_SLOW_N, mix_stroke, MIX_SLOW_ULS, MIX_PREP_Z))
    say("          (P300 default %.2f uL/s, so rate %.3f then %.3f: %s the "
        "default, then %s it.)"
        % (default_uls[p300.mount], rate_for(p300, MIX_FAST_ULS),
           rate_for(p300, MIX_SLOW_ULS),
           "above" if MIX_FAST_ULS > default_uls[p300.mount] else "below",
           "below" if MIX_SLOW_ULS < default_uls[p300.mount] else "above"))
    say("TUBES: P20 works at %.2f mm off the floor (siRNA, Lipofectamine), "
        "P300 at %.2f mm (master mix)."
        % (TUBE_FLOOR_Z_P20, TUBE_FLOOR_Z))
    say("siRNA draw %.2f uL per tube. Dose %.1f uL as ONE drop at rate %.2f."
        % (sirna_draw, DOSE_UL, DISPENSE_RATE))
    say("Tips: %d P20, %d P300." % (n_tips20, n_tips300))
    say("=" * 70)

    # ---- PART 7: helpers ---------------------------------------------
    # `at` remembers which labware each pipette is over. Only a move to
    # different labware can hit something, so only that one rises to SAFE_Z.
    at = {}

    def hop(pip, w):
        if at.get(pip.mount) is not w.parent:
            pip.move_to(w.top(), minimum_z_height=SAFE_Z)
            at[pip.mount] = w.parent

    def pick(pip):
        """Take the next tip by name, rising to SAFE_Z first. Letting the API
        find it could plan a low hop past the Temperature Module."""
        nxt = None
        for rack in pip.tip_racks:
            nxt = rack.next_tip()
            if nxt is not None:
                break
        if nxt is None:
            raise RuntimeError("Out of tips on the %s mount." % pip.mount)
        pip.move_to(nxt.top(), minimum_z_height=SAFE_Z)
        at[pip.mount] = nxt.parent
        pip.pick_up_tip(nxt)

    def done(pip):
        if trash_well is not None:
            pip.move_to(trash_well.top(), minimum_z_height=SAFE_Z)
        at[pip.mount] = None
        pip.drop_tip()

    def wait(minutes):
        if minutes > 0:
            protocol.delay(minutes=minutes)

    def flat_z(ul, floor_area):
        """Flat wells and channels: SUBMERGE under the surface, never below MIN_Z."""
        return MIN_Z if ul <= 0 else max(MIN_Z, ul / floor_area - SUBMERGE)

    def prep_z(ul):
        return flat_z(ul, prep_area)

    def res_z(ul):
        return flat_z(ul, res_area)

    def tube_z(ul):
        """A tube, P300: wider tip, so it must stay higher up the cone."""
        return TUBE_FLOOR_Z

    def tube_z20(ul):
        """A tube, P20: slim tip, reaches the last of a 20 uL stock."""
        return TUBE_FLOOR_Z_P20

    def dry_z(ul):
        """An EMPTY prep well: 2 uL beads up, so there is no surface to aim
        under. Go near the floor and let the drop touch down."""
        return DRY_FLOOR_Z

    def floor_z(ul):
        """Complexes: always drawn from the floor of the prep well."""
        return PREP_FLOOR_Z

    def take(pip, w, volume, z, rate=ASPIRATE_RATE, touch=True):
        """Aspirate, then touch off the wall to shed the outside drop."""
        after = level[w] - volume
        if after < -0.05:
            raise RuntimeError("%s: asked for %.2f uL, %.2f left."
                               % (w.well_name, volume, level[w]))
        hop(pip, w)
        pip.aspirate(volume, w.bottom(z(after)), rate=rate)
        if touch:
            protocol.delay(seconds=1)
            pip.touch_tip(w, v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        level[w] = after

    def give(pip, w, volume, z, rate=ASPIRATE_RATE, push_out=0):
        """Dispense under the surface the well will have afterwards, so the
        liquid is laid in, not dropped through air. push_out sheds a drop too
        small to fall off by itself; 0 wherever the tip ends up submerged."""
        after = level[w] + volume
        hop(pip, w)
        pip.dispense(volume, w.bottom(z(after)), rate=rate, push_out=push_out)
        level[w] = after

    # No pre-wetting anywhere. A dry tip runs its first dispense slightly
    # short, but every tip here does one draw and one dispense, so the
    # shortfall is an offset shared by every condition, not a spread.
    def first_with(pool, volume):
        """The first reservoir channel that still has `volume` above its dead volume."""
        return next((w for w in pool if level[w] - res_dead >= volume - 0.05), None)

    def split_equal(volume, cap):
        """Split a volume into equal parts no bigger than `cap`."""
        if volume <= 0:
            return []
        n = max(1, int(math.ceil(volume / cap)))
        return [volume / n] * n

    def bulk(pip, dest, volume, pool):
        """Reservoir to well, released inside the rim without touching the
        liquid, so one tip can serve many wells."""
        for this in split_equal(volume, P300_CAP):
            src = first_with(pool, this)
            if src is None:
                raise RuntimeError("Reservoir ran out; pour more.")
            take(pip, src, this, res_z, rate=BULK_RATE, touch=False)
            hop(pip, dest)
            pip.dispense(this, dest.top(DISPENSE_FROM_TOP), rate=BULK_RATE)
            pip.blow_out(dest.top(DISPENSE_FROM_TOP))
            if dest in level:
                level[dest] += this

    def mix_strokes(pip, w, stroke, low_z, high_z, fast_uls):
        """The run's one mixing pattern: MIX_FAST_N strokes at fast_uls, then
        MIX_SLOW_N at MIX_SLOW_ULS. Draws at low_z, returns at high_z."""
        if stroke < P300_MIN:
            return
        hop(pip, w)
        for n, speed in ((MIX_FAST_N, fast_uls), (MIX_SLOW_N, MIX_SLOW_ULS)):
            r = rate_for(pip, speed)
            for _ in range(n):
                pip.aspirate(stroke, w.bottom(low_z), rate=r)
                pip.dispense(stroke, w.bottom(high_z), rate=r, push_out=0)

    def half_stroke(pip, w):
        """Half the vessel, or as much as the pipette can take."""
        return min(level[w] * 0.5, (pip.max_volume - 0.5) * 0.8)

    def mix_prep(pip, w):
        """Step 1: fold the siRNA off the floor up into its Opti-MEM. Draws low
        where the siRNA is, returns just under the surface, so each stroke
        turns the well over rather than stirring one spot."""
        high = max(MIX_PREP_Z + 0.5, level[w] / prep_area - 0.5)
        mix_strokes(pip, w, mix_stroke, MIX_PREP_Z, high, MIX_FAST_ULS)

    def mix_master(pip, w):
        """Step 3: the lipid master mix, taken and returned at TUBE_FLOOR_Z.
        No height arithmetic needed - half of even the smallest mix tube still
        stands far above the tip."""
        mix_strokes(pip, w, half_stroke(pip, w), TUBE_FLOOR_Z, TUBE_FLOOR_Z,
                    MIX_FAST_ULS)

    def mix_complex(pip, w):
        """Step 4: the two arms just met, so this is the only mix that can
        shear what it is mixing. Floor to surface, fast strokes at about the
        pipette's default instead of above it."""
        mix_strokes(pip, w, half_stroke(pip, w), prep_z(0), prep_z(level[w]),
                    MIX_COMPLEX_FAST_ULS)

    def change_medium():
        """Column by column: drain to waste, refill, move on. Draining the whole
        plate first would leave the first wells near dry for ~14 min. Two tips
        per column: one that touched spent medium never nears the reservoir."""
        for col in sorted(cols_in_use):
            col_wells = cols_in_use[col]
            pick(p300)
            for w in col_wells:
                for this in split_equal(remove_ul, P300_CAP):
                    hop(p300, w)
                    p300.aspirate(this, w.bottom(REMOVE_Z), rate=ASPIRATE_RATE)
                    bin_ = next((x for x in waste_wells
                                 if level[x] + this <= WASTE_FILL_MAX), None)
                    if bin_ is None:
                        raise RuntimeError("Waste full; add WASTE_CHANNELS.")
                    hop(p300, bin_)
                    p300.dispense(this, bin_.top(-5.0), rate=BULK_RATE)
                    p300.blow_out(bin_.top(-5.0))
                    # A blow-out leaves the plunger past bottom; the next
                    # aspirate would otherwise reset it over the CELL well,
                    # which looks like two aspirations. Reset it here.
                    p300.prepare_to_aspirate()
                    level[bin_] += this
            done(p300)
            pick(p300)
            for w in col_wells:
                bulk(p300, w, topup_ul, growth_wells)
            done(p300)

    if p.do_medium_change:
    # ---- PART 8: the only part that moves the robot -------------------
        say(">> 0. Medium change, column by column")
        change_medium()

    say(">> 1. %d siRNA arm(s), %d at a time: %.2f uL siRNA into the dry well, "
        "%.1f uL Opti-MEM on top, then %d mix stroke(s) of %.1f uL"
        % (len(dosed), INTERLEAVE_N, sirna_draw, optimem_in_arm,
           MIX_FAST_N + MIX_SLOW_N, mix_stroke))
    say("       (%d stroke(s) at %.0f uL/s, then %d at %.0f uL/s; the P300's own "
        "default is %.2f uL/s)"
        % (MIX_FAST_N, MIX_FAST_ULS, MIX_SLOW_N,
           MIX_SLOW_ULS, default_uls[p300.mount]))
    # siRNA goes in FIRST, onto a dry floor: 100 uL landing on a 2 uL drop
    # mixes it, whereas 2 uL added to standing Opti-MEM sits where the tip
    # left it. The P300 tip that pours a well's Opti-MEM also mixes that
    # well, then is binned - never carried on, not even inside a group.
    for g_start in range(0, len(dosed), INTERLEAVE_N):
        group = dosed[g_start:g_start + INTERLEAVE_N]
        say("   group %d of %d: %s"
            % (g_start // INTERLEAVE_N + 1,
               int(math.ceil(len(dosed) / float(INTERLEAVE_N))),
               ", ".join("%s into prep %s" % (c["name"], c["prep"].well_name)
                         for c in group)))
        for c in group:
            if c["source"] is None:
                continue
            w = c["prep"]
            pick(p20)
            take(p20, c["src"], sirna_draw, tube_z20)
            give(p20, w, sirna_draw, dry_z, rate=PREP_RATE,
                 push_out=SIRNA_PUSH_OUT)
            done(p20)
        for c in group:
            w = c["prep"]
            volume = arm_ul if c["kind"] == "reagent_only" else optimem_in_arm
            pick(p300)
            for this in split_equal(volume, P300_CAP):
                src = first_with(optimem_wells, this)
                if src is None:
                    raise RuntimeError("Opti-MEM ran out; pour more.")
                take(p300, src, this, res_z, rate=BULK_RATE, touch=False)
                give(p300, w, this, prep_z, rate=BULK_RATE)
            mix_prep(p300, w)
            done(p300)

    say(">> 2. Opti-MEM into %d master-mix tube(s), %.0f uL total"
        % (len(mix_tubes), optimem_in_mix))
    pick(p300)
    for t, v in zip(mix_tubes, mix_optimem):
        bulk(p300, t, v, optimem_wells)
    done(p300)

    say(">> 3. Master mix: %.2f uL neat Lipofectamine across %d tube(s), P20 at "
        "%.2f mm; then mixed %d x at %.0f uL/s and %d x at %.0f uL/s by the "
        "P300 at %.2f mm"
        % (reagent_neat, len(mix_tubes), TUBE_FLOOR_Z_P20,
           MIX_FAST_N, MIX_FAST_ULS, MIX_SLOW_N, MIX_SLOW_ULS, TUBE_FLOOR_Z))
    pick(p20)
    for t, r in zip(mix_tubes, mix_reagent):
        for this in split_equal(r, P20_CAP):
            take(p20, lipo_tube, this, tube_z20)
            give(p20, t, this, tube_z20)
    done(p20)
    pick(p300)
    for t in mix_tubes:
        mix_master(p300, t)
    done(p300)
    wait(p.stand_min)

    say(">> 4. Combining, %.1f uL into each of %d condition(s), then mixed "
        "%d x at %.0f uL/s and %d x at %.0f uL/s"
        % (arm_ul, len(dosed), MIX_FAST_N, MIX_COMPLEX_FAST_ULS,
           MIX_SLOW_N, MIX_SLOW_ULS))
    for c in dosed:
        pick(p300)
        for this in split_equal(arm_ul, P300_CAP):
            take(p300, c["mix"], this, tube_z)
            give(p300, c["prep"], this, prep_z)
        mix_complex(p300, c["prep"])
        done(p300)

    wait(p.incubation_min)

    say(">> 6. Delivering %.1f uL to %d well(s), one drop each at %.1f mm, "
        "fresh tip every time" % (DOSE_UL, n_dosed_wells, DELIVER_Z))
    for c in dosed:
        for w in c["dests"]:
            pick(p20)
            take(p20, c["prep"], DOSE_UL, floor_z)
            p20.dispense(DOSE_UL, w.bottom(DELIVER_Z), rate=DISPENSE_RATE)
            p20.blow_out(w.bottom(DELIVER_Z))
            done(p20)
    module.deactivate()
    say("DONE: %d dosed well(s), %d untransfected, medium change %s."
        % (n_dosed_wells, n_wells - n_dosed_wells,
           "done" if p.do_medium_change else "skipped"))

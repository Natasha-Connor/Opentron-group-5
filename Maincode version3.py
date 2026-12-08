import math
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "siRNA transfection, 96-well high throughput",
    "author": "Team 5, MRes SSB 2026",
}

# ===========================================================================
# PART 1 - SETTINGS
# ===========================================================================

# ---- Names: labware and pipettes ------------------------------------------
CELL_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
PREP_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
RESERVOIR = "4ti0131_12_reservoir_21000ul"       # used for waste and for medium
TIPS_20, TIPS_300 = "opentrons_96_tiprack_20ul", "opentrons_96_tiprack_300ul"
# A fresh tip for every single transfer needs more than one P20 rack: 20 siRNAs
# at 4 replicates is 110 tips. The second rack goes in the one free slot.
TIPS_20_SLOT_2 = 9

TEMP_MODULE = "temperature module gen2"
TUBE_RACK = "opentrons_24_aluminumblock_nest_1.5ml_screwcap"
TUBE_SLOT = 7
RT_RACK = "e14151500starlab_24_tuberack_1500ul"    # Rack at room temperature 
RT_SLOT = 8

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Names: where each liquid sits -------------------------------------------

SIRNA_POSITIONS = ["A1", "A2", "A3", "A4", "A5", "A6",
                   "B1", "B2", "B3", "B4", "B5", "B6",
                   "C1", "C2", "C3", "C4", "C5", "C6",
                   "D1", "D2"]
TUBE_SCRAMBLED = "D6"

# Room-temperature rack, slot 8 - lipid and medium:
TUBE_LIPO = "A1"
# The lipid master mix. One tube per ~12 conditions at a x10 batch, so several
# positions are reserved; the run fills only as many as it needs.
TUBE_MIX_POSITIONS = ["A2", "A4", "A5", "A6"]

# Reservoir (slot 5): the two media at opposite ends, so they never meet.
GROWTH_CHANNELS, OPTIMEM_CHANNELS = ["A1", "A2"], ["A12", "A11"]

# Waste (slot 4): spread over six channels. One channel taking it all would
# fill up to where the tip dispenses, and the tip would dip into spent medium.
WASTE_CHANNELS = ["A%d" % i for i in range(1, 7)]

FIRST_COLUMN, PREP_FIRST_COLUMN, ROWS_PER_BLOCK = 1, 1, 8

# ---- Heights (mm) -----------------------------------------------------------
# "bottom" heights are up from a well's floor; "top" heights are from its rim
# (+ above, - below). The first three sit close to a hard surface or to cells:
# re-measure before changing them.
REMOVE_Z = 1.0           # above the cell-well floor when removing medium. Also
                         # sets what stays behind: REMOVE_Z x floor area.
PREP_FLOOR_Z = 2.0       # above the prep-well floor when drawing complexes. No
                         # cells there, so it can go lower. Jog it once.
TUBE_FLOOR_Z = 1.0       # above a tube's floor. Higher than the plates on
                         # purpose: a tube mouth is only 8.69 mm across, and at
                         # 1 mm the P300's nozzle sits ~3.7 mm down inside the
                         # tube, where the wider body above the nozzle fouls the
                         # block. Raising it lifts the nozzle by the same amount.
                         # The shallowest tube in the run (Lipofectamine, 17.6 uL
                         # after its draw) stands about 6.5 mm, so the tip still
                         # reaches liquid here with room to spare.
MIN_Z = 2.0              # lowest aim anywhere else
SUBMERGE = 2.0           # how far under the liquid surface the tip aims
DISPENSE_FROM_TOP = -2.0     # just inside the rim, for medium added from above
DELIVER_Z = 5.0          # above the cell-well floor, where the dose is let go.
                         # Inside the well, not over the rim: from the rim a
                         # 20 uL drop falls ~10 mm and can break up or catch the
                         # wall. At 5 mm it falls under 2 mm onto the surface and
                         # still clears 120 uL of liquid by 1.3 mm, so the tip
                         # never touches the well. Measured on the robot.
RESERVOIR_MIN_DEPTH = 3.0    # least depth left in a reservoir channel

# SAFE_Z is measured from the deck, not from a well. The OT-2 plans a move from
# where the tip is to where it is going and does not check what is in between.
# With the Temperature Module in slot 7 the tube block reaches 129.4 mm while
# everything else is under 32 mm, so a low move between two short labware
# could fly into it. Every move from one labware to another rises to SAFE_Z
# first. 140 clears the block by 10.6 mm and stays under the 147 mm ceiling
# (above that the API refuses the move). Re-check if you add taller labware.
SAFE_Z = 140.0

# ---- Volumes (uL) ---------------------------------------------------------------
# Scaling the client's 12-well protocol down by ten puts the siRNA at 0.2 uL per
# well, which no pipette can meter. So each prep well is made BATCH_WELLS wells'
# worth at a time and the robot draws the batch, not the single well. At x10 the
# prep volumes are exactly the client's own 12-well numbers: 2 uL of siRNA into
# 100 uL of Opti-MEM, 2 uL of lipid into 100 uL, 204 uL of complex.
# The draw is then fixed by the batch and does not shrink with fewer replicates.
BATCH_WELLS = 10         # wells' worth of complex made in each prep well
OPTIMEM_PER_WELL = 10.0  # Opti-MEM in each arm, per well dosed (client's 100/10)
# The recipe itself, every figure the client's 12-well protocol divided by ten.
# Fixed rather than asked for: this is the experiment, not a run-day choice, and
# each one has a pipette limit or a well depth standing behind it.
SIRNA_PER_WELL = 0.2     # of the 10 uM working stock: 2 pmol, 16.3 nM on cells
REAGENT_PER_WELL = 0.2   # neat Lipofectamine
DOSE_UL = 20.0           # complex onto the cells, one P20 aspiration
ARRIVAL_UL = 100.0       # medium the cells arrive in (her 1 mL, scaled by ten)
# The medium change takes this much off each well and puts the same amount of
# fresh medium back, so the well returns to the volume it started at and there
# is no second setting to keep in step. 80 of 100 uL is as much as can come off
# while the tip stays in liquid at REMOVE_Z and well clear of the cells; the
# preflight refuses the run if REMOVE_Z is ever raised enough to break that.
EXCHANGE_UL = 80.0       # removed, then replaced, per well

EXCESS = 1.15            # make 15 % more than needed: the last drop never comes out
TUBE_DEAD = 15.0         # left at the bottom of a tube, out of the tip's reach
# A flat-bottom plate's stated volume is a working-volume convention, not the
# well's capacity: the Costar 3370 is declared 200 uL but stands 10.67 mm deep,
# about 340 uL to the brim. The run is allowed this fraction of the real depth,
# worked out from the labware definition rather than trusting the stated number.
PREP_FILL_FRACTION = 0.8
RESERVOIR_DEAD = 500.0   # least left in a reservoir channel
RESERVOIR_FILL_MAX = 14000.0
WASTE_FILL_MAX = 2500.0  # per waste channel. Six channels = 15 mL.
TUBE_LOAD_STEP = 5.0     # tube volumes on the bench sheet round up to this

# What each pipette measures reliably. Many preflight checks enforce these.
P20_MIN, P20_CAP = 1.0, 19.5
P300_MIN, P300_CAP = 20.0, 299.5

# ---- Speeds -------------------------------------------------------------------
# Multipliers on the pipette's default flow rate, not uL/s.
# deafault 7.56
ASPIRATE_RATE = 0.4      # a careful draw
BULK_RATE = 1.0          # medium: full speed
GENTLE_RATE = 0.3        # mixing lipid and complexes: speed shears them
DISPENSE_RATE = 0.5      # the dose drop: at full speed a P20 jets and splashes
PREP_RATE = 0.8          # putting siRNA into Opti-MEM in the prep plate, step 2
                         # only. Faster than ASPIRATE_RATE because nothing there
                         # is fragile yet: no cells in the prep plate, no lipid
                         # until step 3, no complexes until step 4. Still under
                         # the pipette's default, so a shallow well cannot
                         # splash. Aspirating stays slow, for accuracy.
TOUCH_SPEED = 20         # mm/s, a real speed: touching the tip off the wall

# Mixing, as (passes over the volume, most strokes). Complexes get fewer,
# because every pass through the tip shears them.
MIX_LIPID, MIX_COMPLEX, MIX_MIN = (2.0, 25), (1.5, 12), 3

# ---- Run options ----------------------------------------------------------------
TEMP_C = 10              # Temperature Module setting. It chills
                         # the whole block, Lipofectamine included. Not 4 C:
                         # condensation over a 40 min run, and cold
                         # Lipofectamine is thicker and harder to pipette.


# =============================================================================
# PART 2 - QUESTIONS (the form in the Opentrons App before each run)
# =============================================================================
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
    # The three controls, all yes/no, all on by default.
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

    # =========================================================================
    # PART 3 - DECK
    # =========================================================================
    # Slot layout:  10 -         11 -           12 trash
    #                7 siRNA*     8 tubes RT     9 P20 tips 2nd
    #                4 waste      5 reservoir    6 P300 tips
    #                1 cells      2 prep         3 P20 tips
    # Waste sits directly above the cells: spent medium travels one slot, with
    # nothing underneath its path.
    cells = protocol.load_labware(CELL_PLATE, 1)
    prep = protocol.load_labware(PREP_PLATE, 2)
    rack20 = protocol.load_labware(TIPS_20, 3)
    rack20b = protocol.load_labware(TIPS_20, TIPS_20_SLOT_2)
    waste = protocol.load_labware(RESERVOIR, 4)
    reservoir = protocol.load_labware(RESERVOIR, 5)
    rack300 = protocol.load_labware(TIPS_300, 6)
    module = protocol.load_module(TEMP_MODULE, TUBE_SLOT)
    chilled = module.load_labware(TUBE_RACK)      # siRNAs, at TEMP_C
    module.set_temperature(TEMP_C)
    rt = protocol.load_labware(RT_RACK, RT_SLOT)  # lipid and medium, ambient
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=[rack300])
    p20 = protocol.load_instrument(P20, P20_MOUNT,
                                   tip_racks=[rack20, rack20b])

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

    # =========================================================================
    # PART 4 - PLAN
    # =========================================================================

    # ---- 4a. Conditions ------------------------------------------------------
    # `cold` says which rack a condition's tube sits on: True = the chilled
    # block in slot 7, False = the room-temperature rack in slot 8.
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
    dosed = [c for c in conditions if c["kind"] != "untreated"]    # get complex
    sourced = [c for c in conditions if c["source"] is not None]   # have a tube
    n_wells, n_dosed_wells = n_cond * reps, len(dosed) * reps
    n_cols, n_rows = len(cells.columns()), len(cells.rows())

    # ---- 4b. Plate map -------------------------------------------------------
    # Each condition gets: a number, its cell wells ("dests") and a prep well.
    one_per_column = n_cond <= n_cols and reps <= n_rows
    if one_per_column:
        # Start at FIRST_COLUMN if everything still fits there, else column 1.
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

    # Column number -> the wells in it that this run uses. The medium change
    # works through this one column at a time, whichever layout was chosen.
    cols_in_use = {}
    for c in conditions:
        for w in c["dests"]:
            cols_in_use.setdefault(int(w.well_name[1:]) - 1, []).append(w)

    # ---- 4c. Volumes ---------------------------------------------------------
    # One arm, one well's worth: the reagent plus its Opti-MEM. Multiplying by
    # BATCH_WELLS gives the arm actually made, and the draw actually pipetted.
    arm_per_well = SIRNA_PER_WELL + OPTIMEM_PER_WELL
    arm_ul = round(arm_per_well * BATCH_WELLS, 1)      # one arm, whole batch
    complex_ul = round(arm_ul * 2.0, 1)                # siRNA arm + lipid arm

    sirna_draw = round(SIRNA_PER_WELL * BATCH_WELLS, 2)    # one draw per siRNA tube
    optimem_in_arm = round(arm_ul - sirna_draw, 2)     # Opti-MEM in the siRNA arm
    reagent_arm = round(REAGENT_PER_WELL * BATCH_WELLS, 2) # neat lipid per condition

    # A prep well must keep enough behind that the liquid stands deeper than
    # the tip draws from (PREP_FLOOR_Z), or the last replicate comes up short.
    min_prep_depth = PREP_FLOOR_Z + 0.5
    final_prep_ul = round(complex_ul - DOSE_UL * reps, 1)   # after the last dose

    # How much a prep well may really hold, from its own geometry.
    prep_max = round(prep_area * prep["A1"].depth * PREP_FILL_FRACTION, 1)

    # The lipid arm is shared: one master mix serving every dosed condition. At
    # a x10 batch that outgrows a 1.5 mL tube, so it is split over as many tubes
    # as it needs and each condition draws from the one assigned to it.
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

    # Medium change: take EXCHANGE_UL off and put EXCHANGE_UL back. residual_ul
    # is what REMOVE_Z puts out of the tip's reach, and the preflight checks the
    # surface never falls that low, so the full EXCHANGE_UL really comes off.
    residual_ul = round(REMOVE_Z * cells_area, 1)
    remove_ul = EXCHANGE_UL
    topup_ul = EXCHANGE_UL

    # Totals per liquid. Reagent-only gets Opti-MEM in place of siRNA.
    n_reagent_only = sum(1 for c in conditions if c["kind"] == "reagent_only")
    optimem_total = round(optimem_in_arm * len(sourced)
                          + arm_ul * n_reagent_only + optimem_in_mix, 1)
    # No medium change means no growth medium poured and nothing to waste.
    growth_total = (round(max(0.0, topup_ul) * n_wells * EXCESS, 1)
                    if p.do_medium_change else 0.0)
    waste_total = round(remove_ul * n_wells, 1) if p.do_medium_change else 0.0

    # What a well holds when the dose lands. The exchange puts back exactly
    # what it took, so this is the same whether the medium change runs or not.
    final_well_ul = ARRIVAL_UL + DOSE_UL

    # ---- 4d. How much to load ------------------------------------------------
    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(reagent_neat + TUBE_DEAD, TUBE_LOAD_STEP)

    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        """How many reservoir channels a liquid needs, and how much to pour
        into each."""
        n = min(max(1, int(math.ceil(total / per_channel))), max(1, len(available)))
        return n, min(RESERVOIR_FILL_MAX, roundup(total / n + res_dead, 500))

    n_growth_ch, growth_load = channel_plan(growth_total, GROWTH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_total, OPTIMEM_CHANNELS)
    growth_wells = [reservoir[ch] for ch in GROWTH_CHANNELS[:n_growth_ch]]
    optimem_wells = [reservoir[ch] for ch in OPTIMEM_CHANNELS[:n_optimem_ch]]
    # Top-ups are drawn whole, so count how many fit in what was poured.
    topups_available = (n_growth_ch * int((growth_load - res_dead + 0.05) // topup_ul)
                        if topup_ul > 0 else n_wells)
    n_waste_ch = min(len(waste_wells),
                     max(1, int(math.ceil(waste_total / WASTE_FILL_MAX))))

    # ---- 4e. Liquid in every vessel, tips, time ------------------------------
    # The robot cannot see liquid. It keeps a running total of what it put in
    # each vessel and aims the tip from that. Keyed by the well itself, not its
    # name, because several labware have a well called "A1".
    lipo_tube = rt[TUBE_LIPO]
    for c in sourced:
        c["rack"] = chilled if c["cold"] else rt
        c["slot"] = TUBE_SLOT if c["cold"] else RT_SLOT
        c["src"] = c["rack"][c["source"]]

    level = {lipo_tube: lipo_load}
    level.update({t: 0.0 for t in mix_tubes})
    level.update({c["src"]: sirna_load for c in sourced if c["kind"] == "sirna"})
    level.update({w: growth_load for w in growth_wells})
    level.update({w: optimem_load for w in optimem_wells})
    level.update({c["prep"]: 0.0 for c in dosed})
    level.update({w: 0.0 for w in waste_wells})

    # P300: two per column for the medium change (drain, refill) if it runs,
    #       one for Opti-MEM, one to mix the master mix, one per dosed condition.
    # P20:  one per source tube, one for Lipofectamine, and one per DOSED WELL
    #       - a fresh tip for every transfer, replicates included. A tip that
    #       has dispensed once is wetted and delivers slightly more than a dry
    #       one, so sharing a tip across replicates makes the first replicate
    #       differ from the rest. Fresh tips make them all alike.
    n_tips300 = ((2 * len(cols_in_use) if p.do_medium_change else 0)
                 + 2 + len(dosed))
    n_tips20 = len(sourced) + 1 + n_dosed_wells

    # =========================================================================
    # PART 5 - PREFLIGHT: refuse a run that cannot work, before touching cells
    # =========================================================================
    fold_weaker = 5.0 / max(sirna_draw, 0.01)    # what would bring the draw to 5 uL
    checks = [
        # -- Pipette limits --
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
        # -- Volumes fit their vessels --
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
        (n_mix_tubes <= len(TUBE_MIX_POSITIONS),
         "The master mix needs %d tubes of %.0f uL; TUBE_MIX_POSITIONS lists "
         "%d. Add positions, or lower BATCH_WELLS."
         % (n_mix_tubes, tube_max, len(TUBE_MIX_POSITIONS))),
        (not mix_fill or max(mix_fill) <= tube_max,
         "A master-mix tube would hold %.0f uL, over the %.0f uL tube."
         % (max(mix_fill or [0]), tube_max)),
        (max(sirna_load, lipo_load) <= tube_max,
         "A source tube would need more than %.0f uL." % tube_max),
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
        # -- Enough supplies --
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

    # =========================================================================
    # PART 6 - BENCH SHEET: what to load where, printed at the start
    # =========================================================================
    # Every position carries its slot ("S7:A1"). Four labware here have a well
    # called A1, and a bare "A1" is how a reagent ends up in the wrong vessel.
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
    say("siRNA draw %.2f uL per tube. Dose %.1f uL as ONE drop at rate %.2f."
        % (sirna_draw, DOSE_UL, DISPENSE_RATE))
    say("Tips: %d P20, %d P300." % (n_tips20, n_tips300))
    say("=" * 70)

    # =========================================================================
    # PART 7 - HELPERS: how each kind of action is done
    # =========================================================================

    # ---- Travel ---------------------------------------------------------------
    # `at` remembers which labware each pipette is over. Moving to a different
    # labware is the only move that can hit something on the way, so only that
    # move rises to SAFE_Z. Well to well on one plate stays low and fast.
    at = {}

    def hop(pip, w):
        if at.get(pip.mount) is not w.parent:
            pip.move_to(w.top(), minimum_z_height=SAFE_Z)
            at[pip.mount] = w.parent

    def pick(pip):
        """Rise to SAFE_Z and travel to the rack holding the next tip, then take
        that tip by name. With two racks the next tip is not always in the first
        one, and letting the API find it after a move to the wrong rack would
        plan a low hop across the deck, past the Temperature Module."""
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

    # ---- Aiming: how high above the floor to put the tip ----------------------
    # Each takes the volume the vessel will hold once the action is done.
    def flat_z(ul, floor_area):
        """Flat wells and channels: SUBMERGE under the surface, never below MIN_Z."""
        return MIN_Z if ul <= 0 else max(MIN_Z, ul / floor_area - SUBMERGE)

    def prep_z(ul):
        return flat_z(ul, prep_area)

    def res_z(ul):
        return flat_z(ul, res_area)

    def tube_z(ul):
        """Tubes: always TUBE_FLOOR_Z off the floor, whatever the tube holds.
        One fixed height works for any tube shape."""
        return TUBE_FLOOR_Z

    def floor_z(ul):
        """Complexes: always drawn from the floor of the prep well."""
        return PREP_FLOOR_Z

    # ---- Moving liquid ----------------------------------------------------------
    def take(pip, w, volume, z, rate=ASPIRATE_RATE, touch=True):
        """Aspirate from a tracked well, then touch the tip off on the wall to
        shed the drop clinging to its outside."""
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

    def give(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Dispense under the surface the well will have afterwards, so the
        liquid is laid in, not dropped through air (no foam)."""
        after = level[w] + volume
        hop(pip, w)
        pip.dispense(volume, w.bottom(z(after)), rate=rate, push_out=0)
        level[w] = after

    def prewet(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Draw and return once before the real draw. A dry tip holds liquid
        back on its inner wall, so its first dispense comes up short."""
        hop(pip, w)
        aim = w.bottom(z(level[w] - volume))
        pip.aspirate(volume, aim, rate=rate)
        pip.dispense(volume, aim, rate=rate)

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
        """Reservoir to well, released just inside the rim without touching
        the liquid, so one tip can serve many wells."""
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

    # ---- Mixing -------------------------------------------------------------------
    def mix_well(pip, w, z, pre_complex):
        """Draw from the vessel's own floor height, return under the surface,
        slowly. z(0) is that floor: MIN_Z in a plate, TUBE_FLOOR_Z in a tube."""
        vol = level[w]
        stroke = min(vol * 0.5, (pip.max_volume - 0.5) * 0.8)
        if stroke < 1.0:
            return
        passes, most = MIX_LIPID if pre_complex else MIX_COMPLEX
        strokes = min(most, max(MIX_MIN, int(math.ceil(passes * vol / stroke))))
        hop(pip, w)
        for _ in range(strokes):
            pip.aspirate(stroke, w.bottom(z(0)), rate=GENTLE_RATE)
            pip.dispense(stroke, w.bottom(z(level[w])), rate=GENTLE_RATE, push_out=0)

    # ---- Medium change ------------------------------------------------------------
    def change_medium():
        """Column by column: drain a column to waste, refill it, move on.
        Draining the whole plate first would leave the first wells at ~1 mm of
        medium for the whole drain (about 14 min at 72 wells). Two tips per
        column: a tip that has touched spent medium never goes near the clean
        reservoir."""
        for col in sorted(cols_in_use):
            col_wells = cols_in_use[col]
            # Drain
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
                    level[bin_] += this
            done(p300)
            # Refill
            pick(p300)
            src = first_with(growth_wells, topup_ul)
            if src is not None:
                prewet(p300, src, topup_ul, res_z, BULK_RATE)
            for w in col_wells:
                bulk(p300, w, topup_ul, growth_wells)
            done(p300)

    # =========================================================================
    # PART 8 - RUN: the only part that moves the robot
    # =========================================================================

    # ---- 0. Medium change first (optional) -------------------------------------
    if p.do_medium_change:
        say(">> 0. Medium change, column by column")
        change_medium()

    # ---- 1. Opti-MEM into prep wells and the master-mix tube, one tip ----------
    say(">> 1. Opti-MEM into %d prep well(s) and the master mix" % len(dosed))
    pick(p300)
    src = first_with(optimem_wells, optimem_in_arm)
    if src is not None:
        prewet(p300, src, optimem_in_arm, res_z, BULK_RATE)
    for c in dosed:
        # Reagent-only gets Opti-MEM in place of siRNA, so volumes still match.
        volume = arm_ul if c["kind"] == "reagent_only" else optimem_in_arm
        bulk(p300, c["prep"], volume, optimem_wells)
    for t, v in zip(mix_tubes, mix_optimem):
        bulk(p300, t, v, optimem_wells)
    done(p300)

    # ---- 2. siRNA / scrambled / water into prep wells, fresh tip each ----------
    say(">> 2. siRNA into the prep wells, %.2f uL each, fresh tip" % sirna_draw)
    for c in sourced:
        w = c["prep"]
        pick(p20)
        prewet(p20, c["src"], sirna_draw, tube_z)
        take(p20, c["src"], sirna_draw, tube_z)
        give(p20, w, sirna_draw, prep_z, rate=PREP_RATE)
        # Always mixed. It is good practice and costs about four seconds.
        p20.mix(2, min(P20_CAP, level[w] * 0.4), w.bottom(PREP_FLOOR_Z),
                rate=PREP_RATE)
        p20.blow_out(w.top(DISPENSE_FROM_TOP))
        done(p20)

    # ---- 3. Lipid master mix, then stand ----------------------------------------
    say(">> 3. Master mix: %.2f uL neat Lipofectamine across %d tube(s)"
        % (reagent_neat, len(mix_tubes)))
    pick(p20)
    for t, r in zip(mix_tubes, mix_reagent):
        for this in split_equal(r, P20_CAP):
            prewet(p20, lipo_tube, this, tube_z)
            take(p20, lipo_tube, this, tube_z)
            give(p20, t, this, tube_z)
    done(p20)
    pick(p300)
    for t in mix_tubes:
        mix_well(p300, t, tube_z, pre_complex=True)
    done(p300)
    wait(p.stand_min)

    # ---- 4. Master mix into every prep well, one tip per condition --------------
    say(">> 4. Combining, %.1f uL into each of %d condition(s)" % (arm_ul, len(dosed)))
    for c in dosed:
        pick(p300)
        for this in split_equal(arm_ul, P300_CAP):
            take(p300, c["mix"], this, tube_z)
            give(p300, c["prep"], this, prep_z)
        mix_well(p300, c["prep"], prep_z, pre_complex=False)
        done(p300)

    # ---- 5. Incubation ---------------------------------------------------------
    wait(p.incubation_min)

    # ---- 6. Delivery: one draw from the prep floor, one drop above the rim ------
    say(">> 6. Delivering %.1f uL to %d well(s), one drop each at %.1f mm, "
        "fresh tip every time" % (DOSE_UL, n_dosed_wells, DELIVER_Z))
    for c in dosed:
        for w in c["dests"]:
            pick(p20)
            take(p20, c["prep"], DOSE_UL, floor_z)
            p20.dispense(DOSE_UL, w.bottom(DELIVER_Z), rate=DISPENSE_RATE)
            p20.blow_out(w.bottom(DELIVER_Z))
            done(p20)
    # The leftover working solution is discarded, so stop cooling an empty
    # rack rather than leave the block running after the run ends.
    module.deactivate()
    say("DONE: %d dosed well(s), %d untransfected, medium change %s."
        % (n_dosed_wells, n_wells - n_dosed_wells,
           "done" if p.do_medium_change else "skipped"))

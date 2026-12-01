# Mock Lipofectamine-siRNA transfection (dye + buffer only) - OT-2
# Recipe volumes come from the pre-run form (Opentrons App); everything else is set below.
# No pauses during the run.
# Preparation: buffer, dye, mix, buffer standing in for diluted Lipofectamine, mix.
# Then incubation, then the P20 delivers small additions to the receiving plate,
# each one at a different position around the centre of the well.
# Tests liquid handling only, NOT transfection efficiency.
# PROVISIONAL = placeholder. [CONFIRM] = check on the real robot.
# Volumes are NOT validated for 96-well plates.

import csv
import itertools
import math
import random

from opentrons import protocol_api, types

metadata = {
    "apiLevel": "2.19",   # [CONFIRM]
    "protocolName": "Mock Lipofectamine-siRNA delivery (dye + buffer)",
    "author": "Team X",
}

DRY_RUN = False        # True = tips returned to the rack and the incubation shortened to 2 s
CONFIRMED = False      # True only after every [CONFIRM] is checked

# Labware load names [CONFIRM: must match the definitions installed on the robot]
RESERVOIR = "4ti0131_12_reservoir_21000ul"
PREP_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
RECEIVING_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
# Quick test on a laptop that lacks these custom definitions: temporarily swap in
#   nest_12_reservoir_15ml / nest_96_wellplate_2ml_deep / corning_96_wellplate_360ul_flat
TIPS300 = "opentrons_96_tiprack_300ul"   # [CONFIRM]
TIPS20 = "opentrons_96_tiprack_20ul"     # [CONFIRM]
P300_NAME, MOUNT_P300 = "p300_multi_gen2", "left"    # [CONFIRM]
P20_NAME, MOUNT_P20 = "p20_single_gen2", "right"     # [CONFIRM]
P300_MIN_UL = 20 if "gen2" in P300_NAME else 30

# Deck slots [CONFIRM]. Bottom row, left to right: 1 P300 tips | 2 prep plate | 3 receiving plate.
# The reservoir is in slot 6, directly above the receiving plate.
DECK = dict(receiving=3, reservoir=6, prep=2, tips300=(4, 1), tips20=(5, 7))
PREP_COL = 1           # the single preparation column: A1-H1 of the prep plate

# Which reservoir well holds what (each needs its own well)
RESERVOIR_WELLS = dict(dye_stock="A1", diluent="A2", receiving_buffer="A3",
                       blank_buffer="A4", reagent_buffer="A5")

# Recipe volumes in uL (all PROVISIONAL). These are the DEFAULTS of the form shown in the
# Opentrons App before a run; the values typed into the form replace them (see add_parameters).
DYE_UL = 18            # dye stock added to each prep well by the P20
DILUTION_UL = 72       # dilution buffer, added to the prep well first
REAGENT_UL = 90        # buffer standing in for already diluted Lipofectamine
RECEIVING_UL = 100     # buffer already in each receiving well (medium over the cells)
DOSE_UL = 20           # total delivered to each receiving well
DYE_CONC = 1.0         # dye stock concentration, relative units
PREP_VOL_UL = DILUTION_UL + DYE_UL + REAGENT_UL    # recalculated from the form values
FIRST_MIX = (3, 50)    # (reps, volume uL) after the dye is added
SECOND_MIX = (3, 60)   # (reps, volume uL) after the Lipofectamine stand-in is added
INCUBATION_S = 1200    # 20 min

# Delivery comparison. One value per factor = a single baseline; two values = compare them.
# Speeds are PROVISIONAL: set them from the pilot.
OPTIMISE = dict(portion_ul=[5, 10], dispense_speed=[2.0, 15.0])    # 2 x 2 comparison
# OPTIMISE = dict(portion_ul=[10], dispense_speed=[2.0])           # baseline: one setting
REPS = 8                  # independent repeated deliveries per condition
BLANKS_PER_CONDITION = 8  # matched buffer blanks, same settings and same drop positions
SEED = 1
# Receiving plate: dye wells fill columns from column 1, then the blanks start in the next column.
# The robot delivers in plate order (A1..H1, A2..H2, ...). Which condition goes to which well is random.
# P20 tips = 1 (dye) + one per delivery. Baseline: 17 tips, 16 wells. 2 x 2: 65 tips, 64 wells.

# Delivery positions in mm [CONFIRM all on the real plate]
DROP_Z_MM = 6.0            # tip height above the receiving well bottom
DROP_RADIUS_MM = 1.5       # distance of each drop position from the well centre
DROP_START_DEG = 0.0       # angle of the first position (0 = +x direction)
DYE_Z_MM = 3.0             # tip height when adding dye to the prep wells: in air, above the buffer
TIP_RADIUS_MM = 0.75       # PROVISIONAL outer radius of the P20 tip end: measure a real tip
WALL_CLEARANCE_MM = 0.5    # minimum gap between the tip and the well wall
LIQUID_CLEARANCE_MM = 1.0  # minimum gap between the tip and the liquid surface

# Fixed handling (not factors)
P300_SPEED = 94
P20_SPEED = 3.5            # uL/s for P20 aspirating and for the dye additions
GENTLE = 0.5
ASPIRATE_Z = 1.0           # mm above the well bottom [CONFIRM]
ASPIRATE_PAUSE_S = 0.5
DEAD_UL, OVERAGE, RES_DEAD_UL = 20, 0.20, 1000


def add_parameters(parameters):
    # Pre-run form in the Opentrons App (the simulator and python file.py use the defaults).
    parameters.add_int(variable_name="dye_ul", display_name="Dye stand-in for siRNA (uL)",
        description="MOCK: dye stock added to each prep well in place of siRNA stock",
        default=DYE_UL, minimum=1, maximum=20, unit="uL")
    parameters.add_int(variable_name="dilution_ul", display_name="siRNA dilution buffer (uL)",
        description="MOCK: plain buffer in each prep well before the dye is added",
        default=DILUTION_UL, minimum=20, maximum=300, unit="uL")
    parameters.add_int(variable_name="reagent_ul", display_name="Reagent stand-in (uL)",
        description="MOCK: buffer standing in for pre-diluted Lipofectamine, no real reagent",
        default=REAGENT_UL, minimum=20, maximum=300, unit="uL")
    parameters.add_int(variable_name="receiving_ul", display_name="Receiving-well buffer (uL)",
        description="MOCK: buffer standing in for the medium over the cells, no cells used",
        default=RECEIVING_UL, minimum=20, maximum=250, unit="uL")
    parameters.add_int(variable_name="dose_ul", display_name="Total mixture per well (uL)",
        description="MOCK: dye mixture delivered to each receiving well; portions must divide it",
        default=DOSE_UL, minimum=1, maximum=40, unit="uL")


def apply_parameters(params):
    global DYE_UL, DILUTION_UL, REAGENT_UL, RECEIVING_UL, DOSE_UL, PREP_VOL_UL
    DYE_UL, DILUTION_UL, REAGENT_UL = params.dye_ul, params.dilution_ul, params.reagent_ul
    RECEIVING_UL, DOSE_UL = params.receiving_ul, params.dose_ul
    PREP_VOL_UL = DILUTION_UL + DYE_UL + REAGENT_UL


def drop_points(n):
    """(dx, dy) offsets in mm for n additions: evenly spaced on a circle around the well centre,
    so their average is the centre. A single addition goes to the centre."""
    if n == 1:
        return [(0.0, 0.0)]
    angles = [math.radians(DROP_START_DEG + 360.0 * i / n) for i in range(n)]
    return [(DROP_RADIUS_MM * math.cos(a), DROP_RADIUS_MM * math.sin(a)) for a in angles]


def well_radius_mm(well):
    """Largest circle that fits in the well (round: radius, square: half the short side)."""
    d = getattr(well, "diameter", None)
    if d:
        return d / 2.0
    assert well.length and well.width, "Cannot read the well size from the labware definition"
    return min(well.length, well.width) / 2.0


def liquid_height_mm(well, volume_ul):
    """Estimated surface height, assuming a flat-bottom, straight-sided well (1 uL = 1 mm3)."""
    d = getattr(well, "diameter", None)
    area = math.pi * (d / 2.0) ** 2 if d else well.length * well.width
    return volume_ul / area


def check_height(well, z_mm, liquid_ul, what):
    surface = liquid_height_mm(well, liquid_ul)
    assert z_mm >= surface + LIQUID_CLEARANCE_MM, (
        "%s height %.1f mm is too low: estimated liquid surface %.1f mm, need %.1f mm clearance" % (
            what, z_mm, surface, LIQUID_CLEARANCE_MM))
    assert z_mm <= well.depth, "%s height %.1f mm is above the rim (well depth %.1f mm)" % (
        what, z_mm, well.depth)


def check_drop_radius(well):
    limit = well_radius_mm(well) - TIP_RADIUS_MM - WALL_CLEARANCE_MM
    assert 0 <= DROP_RADIUS_MM <= limit, (
        "Drop radius %.2f mm is not allowed: the largest for this well is %.2f mm "
        "(well radius %.2f, tip radius %.2f, wall clearance %.2f)" % (
            DROP_RADIUS_MM, limit, well_radius_mm(well), TIP_RADIUS_MM, WALL_CLEARANCE_MM))


def build_plan():
    """One dict per receiving well, in delivery order: samples, then matched blanks."""
    for k in ("portion_ul", "dispense_speed"):
        assert OPTIMISE.get(k), "OPTIMISE needs portion_ul and dispense_speed"
    for p in OPTIMISE["portion_ul"]:
        assert 1 <= p <= 20 and DOSE_UL % p == 0, \
            "Portion size %s uL must be 1-20 uL and divide the total dose %s uL evenly" % (p, DOSE_UL)
    rng = random.Random(SEED)
    keys = list(OPTIMISE)
    conds = [dict(zip(keys, v)) for v in itertools.product(*OPTIMISE.values())]
    jobs = []
    for cond in conds:
        for rep in range(1, REPS + 1):
            jobs.append(dict(kind="sample", src_lab="prep", src=None, rep=rep, **cond))
        for rep in range(1, BLANKS_PER_CONDITION + 1):
            jobs.append(dict(kind="blank", src_lab="reservoir", src=RESERVOIR_WELLS["blank_buffer"],
                             rep=rep, **cond))
    rng.shuffle(jobs)
    col = 1
    for kind in ("sample", "blank"):       # blocked layout: dye columns first, then blank columns
        kjobs = [j for j in jobs if j["kind"] == kind]
        width = math.ceil(len(kjobs) / 8)
        block = [f"{r}{c}" for c in range(col, col + width) for r in "ABCDEFGH"][:len(kjobs)]
        rng.shuffle(block)                 # conditions are assigned to wells at random inside the block
        for j, w in zip(kjobs, block):
            j["well"] = w
        col += width
    jobs.sort(key=lambda j: (int(j["well"][1:]), j["well"][0]))      # plate order
    ring = [f"{r}{PREP_COL}" for r in "ABCDEFGH"]    # prep source wells follow the delivery order
    k = 0
    for j in jobs:
        if j["kind"] == "sample":
            j["src"] = ring[k % 8]
            k += 1
    c_final = DYE_CONC * DYE_UL / PREP_VOL_UL * DOSE_UL / (RECEIVING_UL + DOSE_UL)
    for i, j in enumerate(jobs, 1):
        j.update(run_id=i, n_additions=DOSE_UL // j["portion_ul"],
                 expected_conc=c_final if j["kind"] == "sample" else 0.0)
    return jobs


def requirements(plan):
    f = 1 + OVERAGE
    n_cols = max(int(p["well"][1:]) for p in plan)
    load = {}
    for p in plan:
        if p["src_lab"] == "prep":
            load[p["src"]] = load.get(p["src"], 0) + DOSE_UL
    n_blank = sum(p["kind"] == "blank" for p in plan)
    return dict(
        n_cols=n_cols,
        prep_need_uL=max(load.values(), default=0) + DEAD_UL,
        fill_dye_stock_uL=8 * DYE_UL * f + RES_DEAD_UL,
        fill_diluent_uL=8 * DILUTION_UL * f + RES_DEAD_UL,
        fill_reagent_buffer_uL=8 * REAGENT_UL * f + RES_DEAD_UL,
        fill_receiving_buffer_uL=n_cols * 8 * RECEIVING_UL * f + RES_DEAD_UL,
        fill_blank_buffer_uL=n_blank * DOSE_UL * f + RES_DEAD_UL,
        p20_tips=1 + len(plan),       # 1 reused dye tip + 1 per delivery
        p300_tip_columns=4,           # receiving fill, dilution buffer, first mix, Lipofectamine stand-in
    )


def run(protocol: protocol_api.ProtocolContext):
    if not CONFIRMED and not protocol.is_simulating():
        raise RuntimeError("CONFIRMED is False: check every [CONFIRM] setting first.")

    apply_parameters(protocol.params)
    plan = build_plan()
    rq = requirements(plan)
    cols = range(1, rq["n_cols"] + 1)

    receiving = protocol.load_labware(RECEIVING_PLATE, DECK["receiving"])
    reservoir = protocol.load_labware(RESERVOIR, DECK["reservoir"])
    prep = protocol.load_labware(PREP_PLATE, DECK["prep"])
    tips300 = [protocol.load_labware(TIPS300, s) for s in DECK["tips300"]]
    tips20 = [protocol.load_labware(TIPS20, s) for s in DECK["tips20"]]
    p300 = protocol.load_instrument(P300_NAME, MOUNT_P300, tip_racks=tips300)
    p20 = protocol.load_instrument(P20_NAME, MOUNT_P20, tip_racks=tips20)
    p300.flow_rate.aspirate = p300.flow_rate.dispense = P300_SPEED
    p20.flow_rate.aspirate = p20.flow_rate.dispense = P20_SPEED

    RW = RESERVOIR_WELLS
    dye_stock, diluent = reservoir[RW["dye_stock"]], reservoir[RW["diluent"]]
    recv_buffer, reagent_buffer = reservoir[RW["receiving_buffer"]], reservoir[RW["reagent_buffer"]]
    prep_row, recv_row = prep.rows()[0], receiving.rows()[0]
    prep_i = PREP_COL - 1
    prep_well, recv_well = prep["A1"], receiving["A1"]

    # checks: liquid, tips, well capacity, volumes and dispensing positions
    assert rq["n_cols"] <= 12, "Design needs more than 96 receiving wells: reduce REPS or BLANKS_PER_CONDITION"
    assert len(set(RW.values())) == len(RW), "Each reservoir role needs its own well"
    for role, well in RW.items():
        need, cap = rq["fill_%s_uL" % role], reservoir[well].max_volume
        assert need <= cap, "Reservoir well %s (%s) needs %.0f uL but holds %.0f" % (well, role, need, cap)
    assert rq["prep_need_uL"] <= PREP_VOL_UL, "Prep wells hold too little for the deliveries"
    assert PREP_VOL_UL <= prep_well.max_volume, "Prep plate well too small for %d uL" % PREP_VOL_UL
    assert RECEIVING_UL + DOSE_UL <= recv_well.max_volume, "Receiving well too small for buffer + dose"
    assert rq["p20_tips"] <= 96 * len(tips20), "Not enough P20 tips"
    assert rq["p300_tip_columns"] <= 12 * len(tips300), "Not enough P300 tip columns"
    for v in (DILUTION_UL, REAGENT_UL, RECEIVING_UL, FIRST_MIX[1], SECOND_MIX[1]):
        assert P300_MIN_UL <= v <= 300, "P300 volume outside range: %s uL" % v
    assert 1 <= DYE_UL <= 20, "P20 dye volume outside 1-20 uL"
    assert FIRST_MIX[1] <= 0.8 * (DILUTION_UL + DYE_UL), "First mix volume too large for the well contents"
    assert SECOND_MIX[1] <= 0.8 * PREP_VOL_UL, "Second mix volume too large for the well contents"
    check_height(prep_well, DYE_Z_MM, DILUTION_UL, "Dye dispense")
    check_height(recv_well, DROP_Z_MM, RECEIVING_UL + DOSE_UL, "Drop")
    if any(p["n_additions"] > 1 for p in plan):
        check_drop_radius(recv_well)

    def finish(pip):
        pip.return_tip() if DRY_RUN else pip.drop_tip()

    def mix(well, reps, vol):
        for _ in range(reps):
            p300.aspirate(vol, well.bottom(1), rate=GENTLE)
            p300.dispense(vol, well.bottom(3), rate=GENTLE, push_out=0)

    def prepare():
        # buffer already covering the cells (medium stand-in), clean P300 tip
        p300.pick_up_tip()
        for c in cols:
            p300.aspirate(RECEIVING_UL, recv_buffer.bottom(1.5))
            p300.dispense(RECEIVING_UL, recv_row[c - 1].bottom(3))
            p300.blow_out(recv_row[c - 1].top(-2))
        finish(p300)
        # dilution buffer first
        p300.pick_up_tip()
        p300.aspirate(DILUTION_UL, diluent.bottom(1.5))
        p300.dispense(DILUTION_UL, prep_row[prep_i].bottom(3))
        finish(p300)
        # dye: one P20 tip for all eight wells, dispensed in air above the buffer so the tip
        # never touches liquid in the wells and the dye stock stays clean
        p20.pick_up_tip()
        for w in prep.columns()[prep_i]:
            p20.aspirate(DYE_UL, dye_stock.bottom(1.5))
            protocol.delay(seconds=ASPIRATE_PAUSE_S)
            p20.dispense(DYE_UL, w.bottom(DYE_Z_MM))
            p20.blow_out(w.top(-2))
        finish(p20)
        # mix the dye into the buffer
        p300.pick_up_tip()
        mix(prep_row[prep_i], *FIRST_MIX)
        finish(p300)
        # buffer standing in for diluted Lipofectamine, from its own reservoir well, then mix
        p300.pick_up_tip()
        p300.aspirate(REAGENT_UL, reagent_buffer.bottom(1.5))
        p300.dispense(REAGENT_UL, prep_row[prep_i].bottom(3), rate=GENTLE)
        mix(prep_row[prep_i], *SECOND_MIX)
        finish(p300)

    def deliver():
        # fresh P20 tip per receiving well, no touch-tip. Each addition goes to a different position;
        # blanks use exactly the same positions as samples.
        for p in plan:
            src = (prep if p["src_lab"] == "prep" else reservoir)[p["src"]]
            dst = receiving[p["well"]]
            p20.pick_up_tip()
            p20.flow_rate.dispense = p["dispense_speed"]
            for dx, dy in drop_points(p["n_additions"]):
                p20.aspirate(p["portion_ul"], src.bottom(ASPIRATE_Z))
                protocol.delay(seconds=ASPIRATE_PAUSE_S)
                p20.dispense(p["portion_ul"], dst.bottom(DROP_Z_MM).move(types.Point(x=dx, y=dy)),
                             push_out=0)
            finish(p20)

    protocol.comment("Preparation")
    prepare()
    protocol.comment("Incubation")
    protocol.delay(seconds=2 if DRY_RUN else INCUBATION_S)
    protocol.comment("Delivery")
    deliver()
    protocol.comment("Done")


if __name__ == "__main__":      # on your laptop: python this_file.py -> design.csv
    rows = build_plan()
    with open("design.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["run_id", "kind", "src_lab", "src", "well", *OPTIMISE,
                                          "n_additions", "rep", "expected_conc"])
        w.writeheader()
        for row in rows:
            w.writerow({k: row[k] for k in w.fieldnames})
    print(requirements(rows))

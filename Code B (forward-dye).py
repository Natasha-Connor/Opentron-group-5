"""
Forward-dye delivery experiment (Opentrons OT-2, API 2.19)

Source plate (slot 2)    = FLUORESCEIN. 200 uL in each of the 16 source wells A1-H2.
Receiving plate (slot 1) = CLEAR BUFFER that receives the fluorescein drops.
                           100 uL buffer in A1-H8, then 20 uL fluorescein per well.
Measurement plate        = RECEIVING PLATE (slot 1). Read this plate on the plate reader.

Receiving-plate layout after the run:
  A1-H8    experimental wells   100 uL buffer + 20 uL fluorescein (robot)
  C9-C12   buffer-only blanks   120 uL buffer (robot), background fluorescence
  A9-A12   delivery references  NOT touched by the robot. Prepare by hand:
  B9-B12                        100 uL buffer + 20 uL of the same fluorescein, fresh tips

Reservoir (slot 5): A1 = fluorescein, A7 = clear buffer.
"""

metadata = {"apiLevel": "2.19"}

# Pipetting heights
LOW = 4.5           # low dispense height, mm above the receiving-well floor
HIGH = 5.5          # high dispense height, mm above the receiving-well floor
RESERVOIR_MM = 1.0  # aspirate from 1.0 mm above the reservoir floor
PREP_Z = -3         # preparation dispense/blow-out: top(-3) = 3 mm below the well rim, no liquid contact

# Costar 3370 = Corning 96-well flat bottom. Use the BUILT-IN Opentrons definition.
# (The custom "costar3370..._200ul" definition sent every well to the same spot.)
SOURCE_PLATE = "corning_96_wellplate_360ul_flat"     # slot 2, fluorescein
RECEIVING_PLATE = "corning_96_wellplate_360ul_flat"  # slot 1, clear buffer receiving fluorescein (measured)
RESERVOIR = "4ti0131_12_reservoir_21000ul"           # slot 5, A1 fluorescein, A7 clear buffer

RES_FLUORESCEIN = "A1"
RES_BUFFER = "A7"

# Preparation volumes (uL)
RECEIVING_BUFFER_UL = 100   # clear buffer in each experimental receiving well
BLANK_BUFFER_UL = 120       # clear buffer in each blank (same final volume as experimental wells)
SOURCE_DYE_UL = 200         # fluorescein in each source well
TRANSFER_UL = 20            # one experimental drop

# Run list (unchanged)
# One line = one run = 4 separate 20 uL transfers of fluorescein from one source well
# into 4 clear-buffer receiving wells.
# (run_id, source_well, receiving_wells, height_mm, tip_policy)
RUNS = [
    ( 1, "A1", ["A1", "A2", "A3", "A4"], LOW , "Fresh"),    # row A, left half
    ( 2, "A2", ["A5", "A6", "A7", "A8"], LOW , "Reuse"),    # row A, right half
    ( 3, "B1", ["B1", "B2", "B3", "B4"], HIGH, "Fresh"),    # row B, left half
    ( 4, "B2", ["B5", "B6", "B7", "B8"], HIGH, "Reuse"),    # row B, right half
    ( 5, "C1", ["C1", "C2", "C3", "C4"], LOW , "Reuse"),    # row C, left half
    ( 6, "C2", ["C5", "C6", "C7", "C8"], HIGH, "Fresh"),    # row C, right half
    ( 7, "D1", ["D1", "D2", "D3", "D4"], HIGH, "Reuse"),    # row D, left half
    ( 8, "D2", ["D5", "D6", "D7", "D8"], LOW , "Fresh"),    # row D, right half
    ( 9, "E1", ["E1", "E2", "E3", "E4"], HIGH, "Fresh"),    # row E, left half
    (10, "E2", ["E5", "E6", "E7", "E8"], HIGH, "Reuse"),    # row E, right half
    (11, "F1", ["F1", "F2", "F3", "F4"], LOW , "Fresh"),    # row F, left half
    (12, "F2", ["F5", "F6", "F7", "F8"], LOW , "Reuse"),    # row F, right half
    (13, "G1", ["G1", "G2", "G3", "G4"], HIGH, "Reuse"),    # row G, left half
    (14, "G2", ["G5", "G6", "G7", "G8"], LOW , "Fresh"),    # row G, right half
    (15, "H1", ["H1", "H2", "H3", "H4"], LOW , "Reuse"),    # row H, left half
    (16, "H2", ["H5", "H6", "H7", "H8"], HIGH, "Fresh"),    # row H, right half
]

BLANKS = ["C9", "C10", "C11", "C12"]   # receiving plate, buffer only (plate-reader background)
RESERVED_REFERENCES = ["A9", "A10", "A11", "A12",
                       "B9", "B10", "B11", "B12"]  # receiving plate, robot never touches; prepared by hand

DELIVER_SOURCE_Z = 1.0         # mm above the source (fluorescein) well floor
DELIVER_ASPIRATE_RATE = 0.4    # x default flow rate
DELIVER_DISPENSE_RATE = 1.0    # x default flow rate


def well_map():
    """Receiving-well mapping for analysis.

    One row per experimental receiving well:
    (run_id, source_well, receiving_well, height_mm, tip_policy, dispense_number)
    dispense_number = 1-4, in receiving-well order within the run.
    With "Reuse", dispense_number is also how many times that tip has dispensed.
    """
    rows = []
    for run_id, src, wells, height, tips in RUNS:
        for n, well in enumerate(wells, start=1):
            rows.append((run_id, src, well, height, tips, n))
    return rows


def deliver_drop(protocol, pip, source, dest, volume):
    """One experimental transfer: aspirate from the source, dispense and blow out at dest.
    No touch-tip, no mixing."""
    pip.aspirate(volume, source.bottom(DELIVER_SOURCE_Z),
                 rate=DELIVER_ASPIRATE_RATE)
    pip.dispense(volume, dest, rate=DELIVER_DISPENSE_RATE)
    pip.blow_out(dest)                                       # blow out at the same dispense position


def check_wells_distinct(protocol, plate, name):
    """Stop the run if two wells sit at the same x/y (broken labware definition)."""
    seen = {}
    for w in plate.wells():
        p = w.top().point
        key = (round(p.x, 1), round(p.y, 1))
        if key in seen:
            raise RuntimeError(f"{name}: wells {seen[key]} and {w.well_name} are at the same "
                               f"position {key}. The labware definition is wrong.")
        seen[key] = w.well_name
    first, last = plate.wells()[0], plate.wells()[-1]          # A1 and H12 on a plate, A1 and A12 on the reservoir
    f, l = first.top().point, last.top().point
    protocol.comment(f"{name}: {first.well_name} at x={f.x:.1f} y={f.y:.1f}, "
                     f"{last.well_name} at x={l.x:.1f} y={l.y:.1f}")


def run(protocol):
    receiving = protocol.load_labware(RECEIVING_PLATE, 1,
                                      "Receiving (clear buffer, receives fluorescein) - MEASURE THIS PLATE")
    source = protocol.load_labware(SOURCE_PLATE, 2, "Source (fluorescein)")
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)     # slot 3: P20 tips
    reservoir = protocol.load_labware(RESERVOIR, 5, "Reservoir (A1 fluorescein, A7 buffer)")
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)   # slot 6: P300 tips
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips300])
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tips20])
    check_wells_distinct(protocol, receiving, "Receiving plate (slot 1)")
    check_wells_distinct(protocol, source, "Source plate (slot 2)")
    check_wells_distinct(protocol, reservoir, "Reservoir (slot 5)")

    # Safety check: the robot must never touch the reserved reference wells.
    robot_wells = {w for _, _, wells, _, _ in RUNS for w in wells} | set(BLANKS)
    overlap = robot_wells & set(RESERVED_REFERENCES)
    if overlap:
        raise RuntimeError(f"Reserved reference wells used by the robot: {sorted(overlap)}")

    # 1) Clear buffer into the RECEIVING plate (slot 1), one P300 tip
    buffer_fill = [(w, RECEIVING_BUFFER_UL) for _, _, wells, _, _ in RUNS for w in wells]  # 64 wells, A1-H8
    buffer_fill += [(w, BLANK_BUFFER_UL) for w in BLANKS]                                   # C9-C12 blanks
    protocol.comment("Step 1: clear buffer (reservoir A7) -> receiving plate A1-H8 (100 uL), C9-C12 (120 uL)")
    p300.pick_up_tip()
    for well, vol in buffer_fill:
        p300.aspirate(vol, reservoir[RES_BUFFER].bottom(RESERVOIR_MM))   # from reservoir A7
        p300.dispense(vol, receiving[well].top(PREP_Z))                  # 3 mm below the rim, no contact
        p300.blow_out(receiving[well].top(PREP_Z))                       # push out the last drop
    p300.drop_tip()                                                      # buffer tip in the bin

    # 2) Fluorescein into the SOURCE plate (slot 2), new P300 tip
    dye_fill = [(src, SOURCE_DYE_UL) for _, src, _, _, _ in RUNS]        # 16 wells, A1-H2
    protocol.comment("Step 2: fluorescein (reservoir A1) -> source plate A1-H2 (200 uL)")
    p300.pick_up_tip()                                                   # new tip, never touches the buffer
    for well, vol in dye_fill:
        p300.aspirate(vol, reservoir[RES_FLUORESCEIN].bottom(RESERVOIR_MM))  # from reservoir A1
        p300.dispense(vol, source[well].top(PREP_Z))                         # 3 mm below the rim, no contact
        p300.blow_out(source[well].top(PREP_Z))                              # push out the last drop
    p300.drop_tip()                                                      # dye tip in the bin

    # 3) The experiment: fluorescein source -> clear-buffer receiving wells
    #    Every dispense has its own aspiration. A reused tip goes back to its source each time.
    for run_id, src, wells, height, tips in RUNS:
        protocol.comment(f"Run {run_id}: source {src} -> {', '.join(wells)} "
                         f"at {height} mm, {tips} tips")
        if tips == "Reuse":
            p20.pick_up_tip()                 # Reuse: one tip for all four transfers
        for well in wells:
            if tips == "Fresh":
                p20.pick_up_tip()             # Fresh: new tip for every transfer
            deliver_drop(protocol, p20, source[src],
                         receiving[well].bottom(height), TRANSFER_UL)
            if tips == "Fresh":
                p20.drop_tip()                # Fresh: bin the tip after each transfer
        if tips == "Reuse":
            p20.drop_tip()                    # Reuse: bin the tip after the fourth transfer

    # 4) Record the mapping in the run log
    protocol.comment("MAP: run_id,source_well,receiving_well,height_mm,tip_policy,dispense_number")
    for row in well_map():
        protocol.comment("MAP: " + ",".join(str(x) for x in row))
    protocol.comment("Done. By hand: A9-A12 and B9-B12 = 100 uL buffer + 20 uL fluorescein (fresh tips). "
                     "Shake the receiving plate the same way for every well, then read slot 1.")

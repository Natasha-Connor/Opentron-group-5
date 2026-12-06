metadata = {"apiLevel": "2.19"}

# Pipetting heights
LOW = 5           # low dispense height, mm above the cell-well floor
HIGH = 6          # high dispense height, mm above the cell-well floor
CONTACT = 3.0       # tip-contact control dispense height, mm above the cell-well floor
RESERVOIR_MM = 2  # aspirate from 1.0 mm above the reservoir floor
PREP_Z = -4         # dispense/blow-out: top(-3) = 4 mm below the well rim

# Labware
SOURCE_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"     # slot 2, fluorescein
CELL_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"       # slot 1, clear buffer that receives fluorescein (measured)
RESERVOIR = "4ti0131_12_reservoir_21000ul"           # slot 5, A1 fluorescein, A7 clear buffer

# Preparing volumes (uL)
CELL_BUFFER_UL = 100
BLANK_BUFFER_UL = 120
SOURCE_DYE_UL = 200
TRANSFER_UL = 20

TRANSFERS_PER_RUN = 3

# Design: 3 heights x 2 tip policies x 3 replicate runs = 18 runs.
# Every run = 3 separate 20 uL transfers of fluorescein from its own source well
# into 3 buffer cell-plate wells (dispense positions 1-3).
# (run_id, source_well_plate, cell_well_plate, height_mm, tip_policy)

# Main runs ( 5 mm and 6 mm): 12 runs, 36 cell-plate wells (A1-F7; columns 4 and 8 left empty)
RUNS = [
    ( 1, "A1", ["A1", "A2", "A3"], LOW , "Fresh"),    # row A: LOW
    ( 2, "A2", ["A5", "A6", "A7"], LOW , "Reuse"),
    ( 3, "B1", ["B1", "B2", "B3"], HIGH, "Fresh"),    # row B: HIGH
    ( 4, "B2", ["B5", "B6", "B7"], HIGH, "Reuse"),
    ( 5, "C1", ["C1", "C2", "C3"], LOW , "Fresh"),    # row C: LOW
    ( 6, "C2", ["C5", "C6", "C7"], LOW , "Reuse"),
    ( 7, "D1", ["D1", "D2", "D3"], HIGH, "Fresh"),    # row D: HIGH
    ( 8, "D2", ["D5", "D6", "D7"], HIGH, "Reuse"),
    ( 9, "E1", ["E1", "E2", "E3"], LOW , "Fresh"),    # row E: LOW
    (10, "E2", ["E5", "E6", "E7"], LOW , "Reuse"),
    (11, "F1", ["F1", "F2", "F3"], HIGH, "Fresh"),    # row F: HIGH
    (12, "F2", ["F5", "F6", "F7"], HIGH, "Reuse"),
]

# Tip-contact control runs (3.0 mm), kept separate from the main runs and run after them.
# 6 runs, 18 cell-plate wells (A9-D11 + G1-G3, G5-G7; column 12, G4 and G8 left empty).
# Fresh: new P20 tip for every transfer. Reuse: one P20 tip for all three transfers, then discard.
# (run_id, source_well_plate, cell_well_plate, height_mm, tip_policy)
CONTROL_RUNS = [
    (13, "A3", ["A9", "A10", "A11"], CONTACT, "Fresh"),
    (14, "B3", ["B9", "B10", "B11"], CONTACT, "Reuse"),
    (15, "C3", ["C9", "C10", "C11"], CONTACT, "Fresh"),
    (16, "D3", ["D9", "D10", "D11"], CONTACT, "Reuse"),
    (17, "E3", ["G1", "G2", "G3"],   CONTACT, "Fresh"),
    (18, "F3", ["G5", "G6", "G7"],   CONTACT, "Reuse"),
]

BLANKS = ["E9", "E10", "E11", "E12"]   # negative control, buffer only (120 uL)
RESERVED_REFERENCES = ["F9", "F10", "F11", "F12",
                       "G9", "G10", "G11", "G12"]  # cell plate, robot never touches;
                                                   # prepared by hand: 100 uL buffer + 20 uL fluorescein

# Expected design counts (checked at the start of run())
EXPECTED_RUNS = 18
EXPECTED_EXPERIMENTAL_WELLS = EXPECTED_RUNS * TRANSFERS_PER_RUN   # 18 runs x 3 transfers = 54
EXPECTED_BLANKS = 4
EXPECTED_REFERENCES = 8
EXPECTED_RUNS_PER_COMBO = 3            # per height x tip policy

DELIVER_SOURCE_Z = 1         # mm above the source (fluorescein) well floor
DELIVER_ASPIRATE_RATE = 0.4
DELIVER_DISPENSE_RATE = 0.5


def deliver_drop(protocol, pip, source, dest, volume):
    pip.aspirate(
        volume,
        source.bottom(DELIVER_SOURCE_Z),
        rate=DELIVER_ASPIRATE_RATE,
    )
    pip.touch_tip(source, v_offset=-2, radius=0.8, speed=20)
    pip.dispense(volume, dest, rate=DELIVER_DISPENSE_RATE)
    pip.blow_out(dest)

def do_runs(protocol, pip, source, cell, runs):
    for run_id, src, wells, height, tips in runs:
        protocol.comment(f"Run {run_id}: {src} -> {', '.join(wells)} "
                         f"at {height} mm, tips: {tips}")
        if tips == "Reuse":
            pip.pick_up_tip()                 # Reuse: one tip for all three transfers
        for well in wells:
            if tips == "Fresh":
                pip.pick_up_tip()             # Fresh: new tip for every transfer
            deliver_drop(protocol, pip, source[src],
                         cell[well].bottom(height), TRANSFER_UL)
            if tips == "Fresh":
                pip.drop_tip()                # Fresh: bin the tip after each transfer
        if tips == "Reuse":
            pip.drop_tip()                    # Reuse: bin the tip after the third transfer


def run(protocol):
    cell = protocol.load_labware(CELL_PLATE, 1)
    source = protocol.load_labware(SOURCE_PLATE, 2)
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)
    reservoir = protocol.load_labware(RESERVOIR, 5)
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips300])
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tips20])

# Safety checks: main runs, tip-contact controls and blanks must not touch
# the reserved reference wells, and no cell-plate well may be used twice.
    main_wells = [w for _, _, wells, _, _ in RUNS for w in wells]
    control_wells = [w for _, _, wells, _, _ in CONTROL_RUNS for w in wells]
    robot_wells_list = main_wells + control_wells + BLANKS
    robot_wells = set(robot_wells_list)

    overlap = robot_wells & set(RESERVED_REFERENCES)
    if overlap:
        raise RuntimeError(f"Reserved reference wells used by the robot: {sorted(overlap)}")

    duplicates = sorted({w for w in robot_wells_list if robot_wells_list.count(w) > 1})
    if duplicates:
        raise RuntimeError(f"Cell-plate wells assigned more than once: {duplicates}")

    source_wells_list = [src for _, src, _, _, _ in RUNS + CONTROL_RUNS]
    src_duplicates = sorted({s for s in source_wells_list if source_wells_list.count(s) > 1})
    if src_duplicates:
        raise RuntimeError(f"Source wells assigned more than once: {src_duplicates}")

# Design checks: 18 runs numbered 1-18, 3 wells per run, 54 experimental wells,
# 4 blanks, 8 references, 3 runs for every height x tip policy combination.
    all_runs = RUNS + CONTROL_RUNS
    run_ids = [r[0] for r in all_runs]
    if run_ids != list(range(1, EXPECTED_RUNS + 1)):
        raise RuntimeError(f"Runs must be numbered 1-{EXPECTED_RUNS} in order, got {run_ids}")
    bad_runs = [r[0] for r in all_runs if len(r[2]) != TRANSFERS_PER_RUN]
    if bad_runs:
        raise RuntimeError(f"Runs without exactly {TRANSFERS_PER_RUN} receiving wells: {bad_runs}")
    experimental_wells = main_wells + control_wells
    if len(experimental_wells) != EXPECTED_EXPERIMENTAL_WELLS:
        raise RuntimeError(f"Expected {EXPECTED_EXPERIMENTAL_WELLS} experimental wells, "
                           f"got {len(experimental_wells)}")
    if len(set(BLANKS)) != EXPECTED_BLANKS:
        raise RuntimeError(f"Expected {EXPECTED_BLANKS} blanks, got {len(set(BLANKS))}")
    if len(set(RESERVED_REFERENCES)) != EXPECTED_REFERENCES:
        raise RuntimeError(f"Expected {EXPECTED_REFERENCES} reference wells, "
                           f"got {len(set(RESERVED_REFERENCES))}")
    for height in (LOW, HIGH, CONTACT):
        for policy in ("Fresh", "Reuse"):
            n = sum(1 for r in all_runs if r[3] == height and r[4] == policy)
            if n != EXPECTED_RUNS_PER_COMBO:
                raise RuntimeError(f"{height} mm / {policy}: expected "
                                   f"{EXPECTED_RUNS_PER_COMBO} runs, got {n}")

# 1) Clear buffer into the CELL plate (slot 1), one P300 tip
    buffer_fill = [(w, CELL_BUFFER_UL) for w in main_wells]                # 36 wells, A1-F7
    buffer_fill += [(w, CELL_BUFFER_UL) for w in control_wells]            # 18 wells, A9-D11 + G1-G7
    buffer_fill += [(w, BLANK_BUFFER_UL) for w in BLANKS]                  # 4 wells, E9-E12 blanks
    p300.pick_up_tip()
    for well, vol in buffer_fill:
        p300.aspirate(vol, reservoir["A7"].bottom(RESERVOIR_MM),rate=0.5)           # from reservoir A7
        p300.dispense(vol, cell[well].top(PREP_Z))                         # 3 mm below the rim
        p300.blow_out(cell[well].top(PREP_Z))
    p300.drop_tip()

# 2) Fluorescein into the SOURCE plate (slot 2), new P300 tip
    dye_fill = [(src, SOURCE_DYE_UL) for src in source_wells_list]         # 18 wells: A1-F2 + A3-F3
    p300.pick_up_tip()                                                     # new tip
    for well, vol in dye_fill:
        p300.aspirate(vol, reservoir["A1"].bottom(RESERVOIR_MM))           # from reservoir A1
        p300.dispense(vol, source[well].top(PREP_Z))                       # 3 mm below the rim
        p300.blow_out(source[well].top(PREP_Z))
    p300.drop_tip()

# 3) The experiment: runs 1-12 at 4.5 / 5.5 mm, fluorescein source -> clear-buffer cell-plate wells
    do_runs(protocol, p20, source, cell, RUNS)

# 4) Tip-contact controls: runs 13-18 at CONTACT height (3.0 mm), Fresh or Reuse per run
    do_runs(protocol, p20, source, cell, CONTROL_RUNS)

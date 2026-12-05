metadata = {"apiLevel": "2.19"}
#Pipetting height
LOW = 5          # low dispense height, mm above the receiving-well floor
HIGH = 6        # high dispense height, mm above the receiving-well floor
POS_CTRL = 3.0     # positive control dispense height, mm above the receiving-well floor
RESERVOIR_MM = 2 # takes liquid from the reservoir floor

# Costar 3370 = Corning 96-well flat bottom. Use the BUILT-IN Opentrons definition.
# (The custom "costar3370..._200ul" definition sent every well to the same spot.)
SOURCE_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"     # slot 2, buffer
RECEIVING_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"  # slot 1, fluorescein
RESERVOIR = "4ti0131_12_reservoir_21000ul"

# Run list
# One line = one run = 4 transfers of 20 uL from one buffer source well into 4 fluorescein receiving wells.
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
# Positive controls at POS_CTRL: one line = one run = 4 transfers of 20 uL from one buffer source well.
# (source, receiving wells, tip policy)
POSITIVE_CONTROLS = [("A5", ["A9", "A10", "A11", "A12"], "Reuse"),  # run 17: buffer A5 -> fluorescein A9-A12
                     ("B5", ["B9", "B10", "B11", "B12"], "Reuse"),  # run 18: buffer B5 -> fluorescein B9-B12
                     ("C5", ["C9", "C10", "C11", "C12"], "Reuse"),  # run 19: buffer C5 -> fluorescein C9-C12
                     ("D5", ["D9", "D10", "D11", "D12"], "Reuse"),  # run 20: buffer D5 -> fluorescein D9-D12
                     ("E5", ["E9", "E10", "E11", "E12"], "Fresh"),  # run 21: buffer E5 -> fluorescein E9-E12
                     ("F5", ["F9", "F10", "F11", "F12"], "Fresh"),  # run 22: buffer F5 -> fluorescein F9-F12
                     ("G5", ["G9", "G10", "G11", "G12"], "Fresh"),  # run 23: buffer G5 -> fluorescein G9-G12
                     ("H5", ["H9", "H10", "H11", "H12"], "Fresh")]  # run 24: buffer H5 -> fluorescein H9-H12
BLANKS = ["A4", "B4"]   # negative control

DELIVER_SOURCE_Z = 1
DELIVER_ASPIRATE_RATE = 0.4
DELIVER_DISPENSE_RATE = 0.5

def deliver_drop(protocol, pip, source_well, receiving_well, height, volume):  # Take the receiving well and height separately
    pip.aspirate(volume, source_well.bottom(DELIVER_SOURCE_Z),
                 rate=DELIVER_ASPIRATE_RATE)
    protocol.delay(seconds=1)  # Added a 1-second wait after aspiration
    pip.touch_tip(source_well, v_offset=-2, radius=0.8, speed=20)  # Added a touch to the clear source-well wall
    pip.dispense(volume, receiving_well.bottom(height),
                 rate=DELIVER_DISPENSE_RATE)  # Apply the receiving height here and dispense at half speed
    pip.blow_out(receiving_well.top(-4))  # Fixed indentation and kept blow-out 3 mm below the receiving-well rim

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
    receiving = protocol.load_labware(RECEIVING_PLATE, 1, "Receiving (fluorescein)")  # slot 1: fluorescin
    source = protocol.load_labware(SOURCE_PLATE, 2, "Source (clear)")                  # slot 2: buffer we masure
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)     # slot 3: P20 tips
    reservoir = protocol.load_labware(RESERVOIR, 5)                    # slot 5: A7 buffer, A1 fluorescein
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)   # slot 6: P300 tips
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips300])
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tips20])
    check_wells_distinct(protocol, receiving, "Receiving plate (slot 1)")
    check_wells_distinct(protocol, source, "Source plate (slot 2)")
    check_wells_distinct(protocol, reservoir, "Reservoir (slot 5)")

# 1) Buffer into the source plate
    clear = [(src, 200) for _, src, _, _, _ in RUNS]          # 200 uL into each of the 16 sources
    clear += [(src, 200) for src, _, _ in POSITIVE_CONTROLS]  # 200 uL into A5-H5 (8 control sources)
    clear += [(well, 120) for well in BLANKS]                 # 120 uL into A4, B4
    p300.pick_up_tip()                                        # one tip for all the buffer
    for well, vol in clear:                                   # repeat for each well in the list above
        p300.aspirate(vol, reservoir["A7"].bottom(RESERVOIR_MM))   # takes it from reservoir A7
        p300.dispense(vol, source[well].top(-4))                   # releases it 3 mm below the rim, no contact
        p300.blow_out(source[well].top(-4))                        # pushes out the last drop
    p300.drop_tip()                                           # buffer tip in the bin

# 2) Fluorescein into the receiving plate
    dye = [w for _, _, wells, _, _ in RUNS for w in wells]          # the 64 experimental receiving wells
    dye += [w for _, wells, _ in POSITIVE_CONTROLS for w in wells]  # A9-H12, the 32 positive-control wells
    p300.pick_up_tip()                                              # new tip, never touches the buffer
    for well in dye:                                                # repeat for each of the 96 wells
        p300.aspirate(100, reservoir["A1"].bottom(RESERVOIR_MM))  # 100 uL from reservoir A1
        p300.dispense(100, receiving[well].top(-4))               # releases it 3 mm below the rim, no contact
        p300.blow_out(receiving[well].top(-4))                    # pushes out the last drop
    p300.drop_tip()                                                 # dye tip in the bin

# 3) The experiment at 4.5 and 5.5 mm
    for run_id, src, wells, height, tips in RUNS:
        if tips == "Reuse":   # Reuse: one tip for all four wells
            p20.pick_up_tip()
        for well in wells:
            if tips == "Fresh":
                p20.pick_up_tip() # Fresh: new tip for every well
            deliver_drop(protocol, p20, source[src], receiving[well], height, 20) # Transfer 20 uL from the clear source into fluorescein at LOW or HIGH
            if tips == "Fresh":
                p20.drop_tip() # Fresh: bin the tip after each well
        if tips == "Reuse":
            p20.drop_tip()  # Reuse: bin the tip after all four wells

    # 4) Positive controls at 3.0 mm (runs 17-24)
    for src, wells, tips in POSITIVE_CONTROLS:
        if tips == "Reuse":   # Reuse: one tip for all four transfers in this control
            p20.pick_up_tip()
        for well in wells:    # Return to the same clear source for each transfer
            if tips == "Fresh":
                p20.pick_up_tip() # Fresh: new tip for every transfer
            deliver_drop(protocol, p20, source[src], receiving[well], POS_CTRL, 20) # Transfer 20 uL at the 3.0 mm tip-contact height
            if tips == "Fresh":
                p20.drop_tip() # Fresh: bin the tip after each well
        if tips == "Reuse":
            p20.drop_tip()  # Reuse: bin the tip after all four control wells

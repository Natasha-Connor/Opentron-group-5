metadata = {"apiLevel": "2.19"}

# Pipetting heights
LOW = 4.5           # low dispense height, mm above the cell-well floor
HIGH = 5.5          # high dispense height, mm above the cell-well floor
RESERVOIR_MM = 1.0  # aspirate from 1.0 mm above the reservoir floor
PREP_Z = -3         # dispense/blow-out: top(-3) = 3 mm below the well rim

# Labware
SOURCE_PLATE = "corning_96_wellplate_360ul_flat"     # slot 2, fluorescein
CELL_PLATE = "corning_96_wellplate_360ul_flat"  # slot 1, clear buffer that receives fluorescein (measured)
RESERVOIR = "4ti0131_12_reservoir_21000ul"           # slot 5, A1 fluorescein, A7 clear buffer

# Preparing volumes (uL)
CELL_BUFFER_UL = 100        
BLANK_BUFFER_UL = 120       
SOURCE_DYE_UL = 200         
TRANSFER_UL = 20            

# Run list 
# 4 separate 20 uL transfers of fluorescein from one source well into 4 buffer cell-plate wells.
# (run_id, source_well_plate, cell_well_plate, height_mm, tip_policy)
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

BLANKS = ["C9", "C10", "C11", "C12"]   # negative control, buffer only 
RESERVED_REFERENCES = ["A9", "A10", "A11", "A12",
                       "B9", "B10", "B11", "B12"]  # cell plate, robot never touches; prepared by hand

DELIVER_SOURCE_Z = 1.0         # mm above the source (fluorescein) well floor
DELIVER_ASPIRATE_RATE = 0.4    
DELIVER_DISPENSE_RATE = 1.0    

def deliver_drop(protocol, pip, source, dest, volume):
    pip.aspirate(volume, source.bottom(DELIVER_SOURCE_Z),
                 rate=DELIVER_ASPIRATE_RATE)
    pip.dispense(volume, dest, rate=DELIVER_DISPENSE_RATE)
    pip.blow_out(dest)                                       # blow out at the same dispense position

def run(protocol):
    cell = protocol.load_labware(CELL_PLATE, 1)        
    source = protocol.load_labware(SOURCE_PLATE, 2)    
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)     
    reservoir = protocol.load_labware(RESERVOIR, 5)    
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)   
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips300])
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tips20])
   
# Safety check: the robot must never touch the reserved reference wells.
    robot_wells = {w for _, _, wells, _, _ in RUNS for w in wells} | set(BLANKS)
    overlap = robot_wells & set(RESERVED_REFERENCES)
    if overlap:
        raise RuntimeError(f"Reserved reference wells used by the robot: {sorted(overlap)}")
      
# 1) Clear buffer into the CELL plate (slot 1), one P300 tip
    buffer_fill = [(w, CELL_BUFFER_UL) for _, _, wells, _, _ in RUNS for w in wells]       # 64 wells, A1-H8
    buffer_fill += [(w, BLANK_BUFFER_UL) for w in BLANKS]                                   # C9-C12 blanks
    p300.pick_up_tip()
    for well, vol in buffer_fill:
        p300.aspirate(vol, reservoir["A7"].bottom(RESERVOIR_MM))         # from reservoir A7
        p300.dispense(vol, cell[well].top(PREP_Z))                       # 3 mm below the rim
        p300.blow_out(cell[well].top(PREP_Z))                       
    p300.drop_tip()                                                      

    # 2) Fluorescein into the SOURCE plate (slot 2), new P300 tip
    dye_fill = [(src, SOURCE_DYE_UL) for _, src, _, _, _ in RUNS]        # 16 wells, A1-H2
    p300.pick_up_tip()                                                   # new tip
    for well, vol in dye_fill:
        p300.aspirate(vol, reservoir["A1"].bottom(RESERVOIR_MM))         # from reservoir A1
        p300.dispense(vol, source[well].top(PREP_Z))                     # 3 mm below the rim
        p300.blow_out(source[well].top(PREP_Z))                           
    p300.drop_tip()                                                     
  
    # 3) The experiment: fluorescein source -> clear-buffer cell-plate wells
    for run_id, src, wells, height, tips in RUNS:
                         f"at {height} mm, {tips} tips")
        if tips == "Reuse":
            p20.pick_up_tip()                 # Reuse: one tip for all four transfers
        for well in wells:
            if tips == "Fresh":
                p20.pick_up_tip()             # Fresh: new tip for every transfer
            deliver_drop(protocol, p20, source[src],
                         cell[well].bottom(height), TRANSFER_UL)
            if tips == "Fresh":
                p20.drop_tip()                # Fresh: bin the tip after each transfer
        if tips == "Reuse":
            p20.drop_tip()                    # Reuse: bin the tip after the fourth transfer

from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "Team5 Experiment 3 pipetting precision",
    "author": "Team 5"}

# Settings
RESERVOIR = "4ti0131_12_reservoir_21000ul"
PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
TIPS_20 = "opentrons_96_tiprack_20ul"
TIPS_20b = "opentrons_96_tiprack_20ul"
TIPS_300 = "opentrons_96_tiprack_300ul"
MOUNT_R = "right"
MOUNT_L = "left"
MIX_VOL_TEST = 20
MIX_REPS_T = 5
MIX_VOL_RATIO = 100
MIX_REPS_RATIO = 5
TOUCH_SPEED = 20

#conditions
ASP_LOW = 0.1
ASP_HIGH = 0.5
DISP_LOW = 0.1
DISP_HIGH = 0.5
HEIGHT_LOW = 0.5
HEIGHT_HIGH = 1.6

def run(protocol: protocol_api.ProtocolContext):

    # Load labware
    plate_test = protocol.load_labware(PLATE, 2)
    reservoir = protocol.load_labware(RESERVOIR, 3)
    tiprack_20 = protocol.load_labware(TIPS_20, 4)
    tiprack_20b = protocol.load_labware(TIPS_20b, 5)

    tiprack_300 = protocol.load_labware(TIPS_300, 6)
    #Conditions are in the following order: aspiration, dispension, height, pre-wetting
    conditions = [
        (ASP_LOW, DISP_LOW, HEIGHT_LOW, False),
        (ASP_LOW, DISP_LOW, HEIGHT_LOW, True),
        (ASP_LOW, DISP_LOW, HEIGHT_HIGH, False),
        (ASP_LOW, DISP_LOW, HEIGHT_HIGH, True),

        (ASP_LOW, DISP_HIGH, HEIGHT_LOW, False),
        (ASP_LOW, DISP_HIGH, HEIGHT_LOW, True),
        (ASP_LOW, DISP_HIGH, HEIGHT_HIGH, False),
        (ASP_LOW, DISP_HIGH, HEIGHT_HIGH, True),

        (ASP_HIGH, DISP_LOW, HEIGHT_LOW, False),
        (ASP_HIGH, DISP_LOW, HEIGHT_LOW, True),
        (ASP_HIGH, DISP_LOW, HEIGHT_HIGH, False),
        (ASP_HIGH, DISP_LOW, HEIGHT_HIGH, True),

        (ASP_HIGH, DISP_HIGH, HEIGHT_LOW, False),
        (ASP_HIGH, DISP_HIGH, HEIGHT_LOW, True),
        (ASP_HIGH, DISP_HIGH, HEIGHT_HIGH, False),
        (ASP_HIGH, DISP_HIGH, HEIGHT_HIGH, True)]

    # Load pipette AFTER loading tip rack
    p20 = protocol.load_instrument("p20_single_gen2",MOUNT_R,
        tip_racks=[tiprack_20, tiprack_20b])
    p300 = protocol.load_instrument("p300_single_gen2", MOUNT_L,
        tip_racks=[tiprack_300])
  
    dye = reservoir["A1"]
    pbs = reservoir["A2"]
    test_wells = plate_test.columns()
    def pre_wet():     
        p20.aspirate(5, dye.bottom(1.5), rate=0.5) 
        p20.dispense(5, dye.bottom(1.5), rate=0.5) 

    # Aspiration function
    def take_20(vol, well, height):
        p20.aspirate(vol, well.bottom(height), rate=0.5)
    def take_300(vol, well, height):
        p300.aspirate(vol, well.bottom(height), rate=0.5)
    # Mixing function
    def mix_small(well):
        for i in range(5):
            p20.aspirate(MIX_VOL_TEST, well.bottom(0.5), rate=0.5)
            p20.dispense(MIX_VOL_TEST, well.bottom(1), rate=0.5, push_out=0)
    
    def mix_large(well):
        for i in range(5):
            p300.aspirate(100, well.bottom(1), rate=1)
            p300.dispense(100, well.bottom(1), rate=1, push_out=0)
    
    # STEP 1: Add pbs to wells
    p300.pick_up_tip()
    for column in test_wells[:8]:
        for well in column:
            take_300(49, pbs, 1.5)
            p300.dispense(49, well.bottom(1),rate=0.5)
            p300.blow_out(well.top(-2))
    for well in test_wells[8]:
        take_300(50, pbs, 1.5)
        p300.dispense(50, well.bottom(1),rate=0.5)
        p300.blow_out(well.top(-2))
    for well in test_wells[9]:
        take_300(196, pbs, 1.5)
        p300.dispense(196, well.bottom(1),rate=0.5)
        p300.blow_out(well.top(-2))
    p300.drop_tip()

    # STEP 2: Add dye to experiment wells
    experimental_wells = [well for column in test_wells[:8] for well in column]
    well_index = 0
    for i in range(4):
        for asp_rate, disp_rate, height, prewet in conditions:
            p20.pick_up_tip()
            well = experimental_wells[well_index]
            if prewet:
                pre_wet()
            p20.aspirate(1, dye.bottom(1.5), rate=asp_rate) 
            p20.dispense(1, well.bottom(height), rate=disp_rate)
            p20.drop_tip() #Because the dispension height looks at whether all the dye is released,
            # mixing with the same pipette may recover any unreleased dye
            p20.pick_up_tip()
            mix_small(well) 
            p20.blow_out(well.top(-2))
            p20.drop_tip()
            well_index += 1

    # STEP 3: Create 8 large ratio wells and take 2 50ul samples of each
    for i, well in enumerate(test_wells[9]):
        p300.pick_up_tip()
        p20.pick_up_tip()
        take_20(4, dye, 1.5)
        p20.dispense(4, well.bottom(1), rate = 0.5)
        p20.blow_out(well.top(-2))
        mix_large(well)
        take_300(100, well, 1)
        p300.dispense(50, test_wells[10][i].bottom(1), rate = 0.5)
        p300.dispense(50, test_wells[11][i].bottom(1), rate = 0.5)
        p300.blow_out(well.top(-2))
        p300.drop_tip()
        p20.drop_tip()
    


# Experiment 3 - testing how small we can pipette with accuracy


from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "TeamX iGEM Fluorescein Serial Dilution",
    "author": "Team X",
}

###Settings  
DRY_RUN = False                      # True = no liquid, tips go back in the rack

RESERVOIR = "4ti0131_12_reservoir_21000ul"  
PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
TIPS = "opentrons_96_tiprack_20ul"
MOUNT = "right"  
MIX_VOL_TEST = 10      # uL
MIX_REPS_T = 10
TOUCH_SPEED = 20 

def run(protocol: protocol_api.ProtocolContext):

    # Labware: plate slot 1, reservoir slot 2, tips slot 4
    plate_test = protocol.load_labware(PLATE, 2)
    reservoir = protocol.load_labware(RESERVOIR, 3)
    tiprack = protocol.load_labware(TIPS, 4)

    p20 = protocol.load_instrument("p20_single_gen2", MOUNT, tip_racks=[tiprack])
    p20.flow_rate.aspirate = 94
    p20.flow_rate.dispense = 94
    p20.flow_rate.blow_out = 150

    dye = reservoir["A1"]          
    water = reservoir["A2"]         
    test_vols = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    test_wells = plate_test.rows()[0][:11]


    def done_with_tips():     # drop or return tips depending on DRY_RUN
        p20.return_tip() if DRY_RUN else p20.drop_tip()

    def take(vol, well, height):    
        # slow aspirate, short pause so liquid settles, slow exit so no drops cling
        p20.aspirate(vol, well.bottom(height), rate=0.5)
        protocol.delay(seconds=0.5)

    def mix_small(well):  ## Although, Opentrons have a built-in mix command, we set separate aspirate and dispense rates to avoid splashing and bubbles. 
        # slow up, fast down to mix; last stroke slow so the tip drains
        for i in range(MIX_REPS_T):
            p20.aspirate(MIX_VOL_TEST, well.bottom(0.3), rate=0.5)
            p20.dispense(MIX_VOL_TEST, well.bottom(1),
                          rate=0.25 if i == MIX_REPS_T - 1 else 3, push_out=0)


    # 2b - prepare test ratios. adding dye to all
    p20.pick_up_tip()
    for row in plate_test.rows():
            for well, vol in zip(row[:11], test_vols):
                take(20-vol, water, 1.5)
                p20.dispense(20-vol, well.bottom(2))
                p20.blow_out(well.top(-2))
    done_with_tips()
    for row in plate_test.rows():
        for well, vol in zip(row[:11], test_vols):
            if vol == 0:
                continue
            p20.pick_up_tip()
            take(vol, dye, 1.5)
            p20.dispense(vol, well.bottom(2))
            p20.blow_out(well.top(-2))
            mix_small(well)
            done_with_tips()



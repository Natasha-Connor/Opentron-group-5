from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "TeamX iGEM Fluorescein Serial Dilution",
    "author": "Team X",
}

# Settings
DRY_RUN = False

RESERVOIR = "4ti0131_12_reservoir_21000ul"
PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
TIPS_20 = "opentrons_96_tiprack_20ul"
TIPS_300 = "opentrons_96_tiprack_300ul"


MOUNT_R = "right"
MOUNT_L = "left"

MIX_VOL_TEST = 20
MIX_REPS_T = 10
TOUCH_SPEED = 20


def run(protocol: protocol_api.ProtocolContext):

    # Load labware
    plate_test = protocol.load_labware(PLATE, 2)
    reservoir = protocol.load_labware(RESERVOIR, 3)
    tiprack_20 = protocol.load_labware(TIPS_20, 4)
    tiprack_300 = protocol.load_labware(TIPS_300, 5)


    # Load pipette AFTER loading tip rack
    p20 = protocol.load_instrument(
        "p20_single_gen2",
        MOUNT_R,
        tip_racks=[tiprack_20]
    )
    p300 = protocol.load_instrument(
        "p300_single_gen2",
        MOUNT_L,
        tip_racks=[tiprack_300]
    )


    ASPIRATE_RATE = 0.4      # a careful draw
    GENTLE_RATE = 0.3        # mixing lipid and complexes: speed shears them
    DISPENSE_RATE = 0.5   
    # Define liquids
    dye = reservoir["A1"]
    water = reservoir["A2"]

    test_vols = [0, 1, 2, 3, 4, 5, 6, 7, 8]
    test_wells = plate_test.rows()

    # Tip handling
    def done_with_tips_20():
        if DRY_RUN:
            p20.return_tip()
        else:
            p20.drop_tip()
    def done_with_tips_300():
        if DRY_RUN:
            p300.return_tip()
        else:
            p300.drop_tip()
    # Aspiration function
    def take_20(vol, well, height):
        p20.aspirate(vol, well.bottom(height), rate=ASPIRATE_RATE)
        protocol.delay(seconds=0.5)
    def take_300(vol, well, height):
        p300.aspirate(vol, well.bottom(height), rate=ASPIRATE_RATE)
        protocol.delay(seconds=0.5)
    # Mixing function
    def mix_small(well):
        for i in range(MIX_REPS_T):
            p20.aspirate(
                MIX_VOL_TEST,
                well.bottom(0.3),
                rate=GENTLE_RATE
            )
            p20.dispense(
                MIX_VOL_TEST,
                well.bottom(1),
                rate=GENTLE_RATE,
                push_out=0
            )
    # Add 50ul to each well
    p300.pick_up_tip()

    for row in test_wells:
        for well, vol in zip(row, test_vols):
            take_300(50, water, 1.5)
            p300.dispense(50, well.bottom(2),rate=DISPENSE_RATE)
            p300.blow_out(well.top(-2))
    done_with_tips_300()
    # Add 20-vol to all wells
    p20.pick_up_tip()

    for row in test_wells:
        for well, vol in zip(row, test_vols):
            take_20(20-vol, water, 1.5)
            p20.dispense(20-vol, well.bottom(2),rate=DISPENSE_RATE)
            p20.blow_out(well.top(-2))

    done_with_tips_20()

    # Add dye to each well
    for row in test_wells:
        for well, vol in zip(row, test_vols):
            if vol == 0:
                continue
            p20.pick_up_tip()
            take_20(vol, dye, 1.5)
            p20.dispense(vol, well.bottom(2),rate=DISPENSE_RATE)
            p20.blow_out(well.top(-2))
            mix_small(well)
            done_with_tips_20()
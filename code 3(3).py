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
TIPS = "opentrons_96_tiprack_20ul"

MOUNT = "right"
MIX_VOL_TEST = 10
MIX_REPS_T = 10
TOUCH_SPEED = 20


def run(protocol: protocol_api.ProtocolContext):

    # Load labware
    plate_test = protocol.load_labware(PLATE, 2)
    reservoir = protocol.load_labware(RESERVOIR, 3)
    tiprack = protocol.load_labware(TIPS, 4)

    # Load pipette AFTER loading tip rack
    p20 = protocol.load_instrument(
        "p20_single_gen2",
        MOUNT,
        tip_racks=[tiprack]
    )

    p20.flow_rate.aspirate = 94
    p20.flow_rate.dispense = 94
    p20.flow_rate.blow_out = 150

    # Define liquids
    dye = reservoir["A1"]
    water = reservoir["A2"]

    test_vols = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    test_wells = plate_test.rows()

    # Tip handling
    def done_with_tips():
        if DRY_RUN:
            p20.return_tip()
        else:
            p20.drop_tip()

    # Aspiration function
    def take(vol, well, height):
        p20.aspirate(vol, well.bottom(height), rate=0.5)
        protocol.delay(seconds=0.5)

    # Mixing function
    def mix_small(well):
        for i in range(MIX_REPS_T):
            p20.aspirate(
                MIX_VOL_TEST,
                well.bottom(0.3),
                rate=0.5
            )
            p20.dispense(
                MIX_VOL_TEST,
                well.bottom(1),
                rate=0.25 if i == MIX_REPS_T - 1 else 3,
                push_out=0
            )

    # 2b - Add water to all wells
    p20.pick_up_tip()

    for row in test_wells:
        for well, vol in zip(test_wells, test_vols):
            take(20-vol, water, 1.5)
            p20.dispense(20-vol, well.bottom(2))
            p20.blow_out(well.top(-2))

    done_with_tips()

    # Add dye to each well
    for row in test_wells:
        for well, vol in zip(test_wells, test_vols):

            if vol == 0:
                continue

            p20.pick_up_tip()

            take(vol, dye, 1.5)
            p20.dispense(vol, well.bottom(2))
            p20.blow_out(well.top(-2))

            mix_small(well)

            done_with_tips()
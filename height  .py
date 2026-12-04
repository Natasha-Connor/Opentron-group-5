
metadata = {"apiLevel": "2.19"}

# Heights in mm above the well floor.
CONTACT = 3.0
LOW = 4.5
HIGH = 5.5
RESERVOIR_MM = 1  # Aspirate 1 mm above the reservoir floor.

PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
RESERVOIR = "4ti0131_12_reservoir_21000ul"

TESTS = [
    ("H1", "HIGH", HIGH),
    ("H2", "LOW", LOW),
    ("H3", "CONTACT", CONTACT),
]


def run(protocol):
    plate = protocol.load_labware(PLATE, 1, "Test plate")
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)
    reservoir = protocol.load_labware(RESERVOIR, 5)
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)

    p300 = protocol.load_instrument(
        "p300_single_gen2", "left", tip_racks=[tips300]
    )
    p20 = protocol.load_instrument(
        "p20_single_gen2", "right", tip_racks=[tips20]
    )

    # Liquid sources
    water = reservoir["A7"]
    dye = reservoir["A1"]

    # Prefill H1-H3 with 100 µL water per well using one P300 tip.
    p300.pick_up_tip()

    for well, _, _ in TESTS:
        p300.aspirate(
            100, water.bottom(RESERVOIR_MM), rate=0.5
        )
        protocol.delay(seconds=1)
        p300.move_to(water.top(), speed=20)
        p300.dispense(100, plate[well].top(-2))
        p300.blow_out(plate[well].top(-2))

    p300.drop_tip()

    # Dispense 20 µL dye at each test height using one P20 tip.
    p20.pick_up_tip()

    for well, name, height in TESTS:
        target = plate[well].bottom(height)

        # Aspirate dye from reservoir A1.
        p20.aspirate(
            20, dye.bottom(RESERVOIR_MM), rate=0.4
        )

        p20.move_to(target)

        protocol.pause(
            f"{well} {name} ({height} mm): Is the tip touching the water? "
            "Resume and watch how the drop reaches the water."
        )

        p20.dispense(20, target, rate=0.5)
        p20.blow_out(target)

        protocol.pause(
            f"{well} done. Inspect the well, then resume."
        )

    p20.drop_tip()

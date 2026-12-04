metadata = {"apiLevel": "2.19"}

# Short height test: water only. H1 = HIGH, H2 = LOW, H3 = CONTACT (plate in slot 1)
CONTACT = 3.0       # contact height, mm above the well floor (tip should sit in the water)
LOW = 4.5           # low dispense height, mm above the well floor
HIGH = 5.5          # high dispense height, mm above the well floor
RESERVOIR_MM = 1.0  # takes liquid 1 mm above the reservoir floor

PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"   # same plate as the main run
RESERVOIR = "4ti0131_12_reservoir_21000ul"
TESTS = [("H1", "HIGH", HIGH),
         ("H2", "LOW", LOW),
         ("H3", "CONTACT", CONTACT)]


def run(protocol):
    plate = protocol.load_labware(PLATE, 1, "Test plate")                # slot 1
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)       # slot 3: P20 tips
    reservoir = protocol.load_labware(RESERVOIR, 5)                      # slot 5: water in A7
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)     # slot 6: P300 tips
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tips300])
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tips20])

    water = reservoir["A7"]

    # 1) 100 uL water from A7 into H1, H2 and H3 (one P300 tip)
    p300.pick_up_tip()
    for well, _, _ in TESTS:
        p300.aspirate(100, water.bottom(RESERVOIR_MM))
        p300.dispense(100, plate[well].top(-2))
        p300.blow_out(plate[well].top(-2))
    p300.drop_tip()

    # 2) P20: 20 uL from A7 into H1 (HIGH), H2 (LOW), H3 (CONTACT) (one P20 tip)
    p20.pick_up_tip()
    for well, name, height in TESTS:
        p20.aspirate(20, water.bottom(RESERVOIR_MM), rate=0.4)
        p20.move_to(plate[well].bottom(height))     # go to the test height and stop there
        protocol.pause(f"{well} {name} ({height} mm): is the tip touching the water? Resume to dispense.")
        p20.dispense(20, plate[well].bottom(height))
        p20.blow_out(plate[well].bottom(height))
        protocol.pause(f"{well} {name} done. Look at the well, then Resume.")
    p20.drop_tip()

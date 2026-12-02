"""
Dye-and-buffer 96-well pilot - OT-2, single-channel P20 + P300
Team X, MRes SSB Opentrons Hackathon 2026. Client: Maria Weinert, Skene lab.

This is NOT the transfection protocol. Everything here is clear buffer and
fluorescein: a pilot whose only job is to settle the two questions the real
protocol cannot answer on cells, namely whether a centred 20 uL addition
lands at all, and whether it matters which height it is released from.

WHAT IS NEW, AND WHY

The pre-run form is gone. Every number lives in the SETTINGS block below,
because a height pilot is a protocol you edit between runs: you run it, read
the plate, change two numbers and run it again. A form is the right shape for
an experiment whose values are known and whose operator is the client; it is
the wrong shape for one whose whole purpose is to find two of the values out.

That block has two halves. The first, TO BE SET, is blank: eleven values that
this pilot exists to determine, or whose right answer is a property of your
bench and not of the protocol. The run refuses to start while any is None and
names the ones still missing, so the file cannot move the gantry on a number
nobody chose. The second half is everything already specified - the volumes,
the plate maps, the labware, the pipette ranges - and needs no decision.

The two dilutions have moved off the Eppendorf rack and onto a preparation
plate. Four independent batches are made from the same fluorescein stock, one
per receiving row, so a pipetting error in one batch cannot reach the other
three - which is exactly what a shared master mix in a tube cannot promise.

Delivery is one centred 20 uL dispense. No air gap, no touch-tip in the
receiving well, no mixing afterwards. The 12-well protocol's six-point wall
release and the old 19.5 uL load cap are both gone: at 20 uL the cap would
split the dose into two aspirations, which is the one thing a height pilot
must not do, because then there is no single release height to measure.

An empty well is still a stop. The dispense height is a number you set, and
the robot cannot see whether there is liquid under it, so PREFILL_EMPTY_PLATE
and the state of the plate have to agree. See the preflight.

THE MEDIUM EXCHANGE replaces the old prefill-only step. The default is that
the 24 assigned wells already hold 100 uL of clear buffer; the robot removes
it to waste and lays down 100 uL of fresh. With PREFILL_EMPTY_PLATE = True it
puts the first 100 uL in itself and then does the same exchange, so the dry
and wet cases converge on the same plate state before any dye arrives.

Spent medium and the clean reservoir never share a tip. The removal tip only
ever sees receiving wells and the waste trough; the fresh-buffer tip only ever
sees the reservoir and the air above a well.

WHO DOES WHAT follows from the volume, as before:

    P300   bulk buffer - prefill, removal, fresh medium, Opti-MEM into the
           prep plate, and the 71.4 uL arm transfer
    P20    1.4 uL fluorescein, 2 uL mock Lipofectamine, and every 20 uL dose

COUNTS THIS RUN MUST HIT, asserted at the end rather than hoped for:
    24 wells exchanged, 18 robot additions of 20 uL, 4 left for the hand.
    22 wells therefore end with a 20 uL addition in them.

Not automated: the four hand-pipetted references, which are the point of
having them, and the plate read.
"""

import math
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "Dye-and-buffer 96-well pilot (height + reuse, P300 + P20)",
    "author": "Team X, MRes SSB 2026",
}

# =============================================================================
# SETTINGS - everything you may want to change between runs is in this block.
# Nothing below it needs editing to change an experiment.
# =============================================================================

# ---- Run mode ---------------------------------------------------------------
DRY_RUN = False        # tips returned to the rack instead of binned
CONFIRMED = True       # set True once the deck and labware are checked

# =============================================================================
# TO BE SET - these are deliberately left blank. Every one of them is a value
# this pilot is supposed to determine, or one whose right answer depends on
# your bench rather than on anything the code can work out. The run refuses to
# start while any is None and names the ones still missing, so a half-filled
# file cannot quietly move the gantry with a guessed number in it.
#
# Nothing below this block is blank: the volumes, the plate maps and the
# labware are as specified and need no decision from you.
# =============================================================================

# ---- The two heights this pilot exists to measure ---------------------------
# Millimetres above the receiving well's inner bottom, at the well centre.
# Run the short height pilot, read the plate, then set them here. Once set,
# the run start prints them next to the computed liquid surface and the well
# depth, so you can see where they actually sit.
LOW_DISPENSE_Z = None
HIGH_DISPENSE_Z = None

# Which of the two the blank additions (prep F2 -> receiving B10, D10) use.
BLANK_HEIGHT = None            # "low" or "high"

# ---- Speeds, as multiples of each pipette's default flow rate --------------
# Dispense wants to be fixed for the whole pilot: one that varies the height
# AND the speed measures two things at once and resolves neither. Pick a value
# and leave it alone until the heights are settled.
DISPENSE_RATE = None           # delivery of the 20 uL dose
ASPIRATE_RATE = None           # small/accuracy-critical draws, and mixing
BULK_RATE = None               # buffer in and out of the reservoir and waste

# ---- How deep to go, and how far to stay off ------------------------------
# REMOVE_Z is how close to the well floor the tip goes when pulling spent
# medium: too high and it leaves some, too low and it scrapes. SUBMERGE is how
# far under a believed liquid surface a tip aims, anywhere in the protocol.
# DISPENSE_FROM_TOP is the clearance for bulk dispensing, negative, below the
# rim: it is what keeps one tip clean across many wells.
REMOVE_Z = None                # mm above the receiving well floor
SUBMERGE = None                # mm below the surface a tip aims for
DISPENSE_FROM_TOP = None       # mm relative to the rim, negative

# ---- Mixing in a prep well -------------------------------------------------
PREP_MIX_UL = None             # stroke size; must be under half the well
PREP_MIX_REPS = None           # strokes per well

# =============================================================================
# END OF TO BE SET
# =============================================================================

# ---- The medium exchange ----------------------------------------------------
PREFILL_EMPTY_PLATE = False    # True if the 24 wells arrive dry
START_MEDIUM_UL = 100.0        # what the wells hold before the exchange
REMOVE_UL = 100.0              # drawn out to waste
FRESH_MEDIUM_UL = 100.0        # laid down afterwards

# ---- The dose --------------------------------------------------------------
DOSE_UL = 20.0                 # one aspiration, one dispense, never split

# ---- Preparation plate recipe, per well ------------------------------------
DYE_UL = 1.4                   # fluorescein (or vehicle, in the blank row)
DYE_OPTIMEM_UL = 70.0          # into the same well
LIPO_UL = 2.0                  # mock Lipofectamine stock
LIPO_OPTIMEM_UL = 100.0        # into the same well
COMBINE_UL = 71.4              # column 8 -> column 2, same row

# ---- Consumption per finished dye batch, for the preflight to check -------
# 4 robot additions + 1 hand-pipetted reference = 100 uL of the 142.8 made.
ADDITIONS_PER_BATCH = 4
HAND_ADDITIONS_PER_BATCH = 1

# ---- Labware. Swap a definition here and the geometry follows. ------------
RECEIVING_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
# The prep plate is the same definition on purpose: 142.8 uL stands 3.8 mm
# deep in it, which is enough to aim a tip under, and the lab already has it.
# A 2 mL deep-well block would hold the same volume as a 2 mm puddle on a
# wide floor, which is worse to aspirate from, not better.
PREP_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
TUBE_RACK = "opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap"
RESERVOIR = "4ti0131_12_reservoir_21000ul"
WASTE_LABWARE = "nest_1_reservoir_195ml"
TIPS_300, TIPS_20 = "opentrons_96_tiprack_300ul", "opentrons_96_tiprack_20ul"

SLOT_RECEIVING = 1
SLOT_TIPS_300 = 2
SLOT_TIPS_20 = 3
SLOT_TUBES = 4
SLOT_RESERVOIR = 5
SLOT_PREP = 6
SLOT_WASTE = 9

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Sources ---------------------------------------------------------------
# Reservoir: two separate assignments in one trough. Both are clear buffer in
# this pilot, but they stand for two different liquids in the real protocol
# and are never drawn from the same channels, so a mix-up on the cells run
# cannot be learned here as a habit.
FRESH_CHANNELS = ["A1", "A2", "A3", "A4", "A5", "A6"]        # fresh medium sub.
OPTIMEM_CHANNELS = ["A7", "A8", "A9", "A10", "A11", "A12"]   # Opti-MEM sub.

TUBE_LIPO = "A1"        # clear mock Lipofectamine stock
TUBE_VEHICLE = "A2"     # clear blank vehicle
TUBE_DYE = "A3"         # fluorescein stock, the only dye on the deck

# ---- Preparation plate map -------------------------------------------------
# One row per receiving row. Column 8 is the reagent arm, column 2 the dye arm
# and then the finished batch. Row F is the blank, built identically with
# vehicle in place of fluorescein.
PREP_ROWS = ["B", "C", "D", "E"]
PREP_BLANK_ROW = "F"
PREP_DYE_COL, PREP_LIPO_COL = 2, 8

# ---- Receiving plate map. Fixed; this is the experiment. -------------------
# source     the prep well the dose comes from
# fresh      wells that each get their own tip
# pair       (first, second) on ONE tip: dispense into first, return to the
#            same prep well, draw again, dispense into second
# hand       exchanged by the robot, dosed by you from the same prep well
RECEIVING_MAP = [
    {"row": "B", "source": "B2",
     "fresh": [("B2", "low"), ("B3", "low")],
     "pair": ("B5", "B6", "high"), "hand": "B8"},
    {"row": "C", "source": "C2",
     "fresh": [("C5", "high"), ("C6", "high")],
     "pair": ("C2", "C3", "low"), "hand": "C8"},
    {"row": "D", "source": "D2",
     "fresh": [("D5", "low"), ("D6", "low")],
     "pair": ("D2", "D3", "high"), "hand": "D8"},
    {"row": "E", "source": "E2",
     "fresh": [("E2", "high"), ("E3", "high")],
     "pair": ("E5", "E6", "low"), "hand": "E8"},
]
BLANK_TARGETS = ["B10", "D10"]      # 20 uL of blank mix from prep F2
EXCHANGE_ONLY = ["C10", "E10"]      # medium exchange, no addition

# ---- Vessel limits and geometry -------------------------------------------
EXCESS = 1.15                  # spare bulk buffer so the last well is not short
TUBE_DEAD = 15.0               # uL no pipette recovers from a 1.5 mL tube
TUBE_MAX = 1500.0
TUBE_LOAD_STEP = 25.0          # round the stated tube load up to this

RESERVOIR_DEAD = 500.0         # uL, manufacturer's rough figure
RESERVOIR_MIN_DEPTH = 3.0      # mm of liquid the tip needs to aim into
RESERVOIR_FILL_MAX = 14000.0   # uL working fill of one channel
WASTE_MAX = 150000.0           # uL working fill of the waste trough

# 1.5 mL Safe-Lock cone, for aiming into a tube
EP_CONE_UL, EP_CONE_MM, EP_BARREL_UL_PER_MM = 320.0, 17.0, 59.4
MIN_Z = 1.0                    # mm; a hard floor, not a tuning knob: no aim
                               # computed anywhere in this file ever goes lower
TOUCH_SPEED = 20               # mm/s for the source-tube touch-off. Not blank
                               # because it is a fix, not a choice: the 60 mm/s
                               # default flicks liquid off the tip.

P20_MIN, P20_MAX = 1.0, 20.0
P300_MIN, P300_MAX = 20.0, 300.0
# The delivery cap is the full 20 uL, not 19.5. At 19.5 a 20 uL dose becomes
# two aspirations and the pilot loses the single release it is there to see.
P20_DELIVERY_CAP = 20.0
P20_CAP = P20_MAX - 0.5        # ordinary small transfers, where splitting is fine
P300_CAP = P300_MAX - 0.5

# =============================================================================
# END OF SETTINGS
# =============================================================================


def run(protocol: protocol_api.ProtocolContext):
    if not CONFIRMED and not protocol.is_simulating():
        raise RuntimeError("CONFIRMED is False: check the deck and labware first.")

    # ---- Nothing is blank. This runs before any arithmetic, so an unset
    # value cannot reach a volume calculation, a height, or the gantry. -----
    unset = [(n, why) for n, why in [
        ("LOW_DISPENSE_Z", "mm above the receiving well floor, low arm of the "
                           "pilot; try something just clear of the medium"),
        ("HIGH_DISPENSE_Z", "mm above the receiving well floor, high arm; must "
                            "be greater than LOW_DISPENSE_Z"),
        ("BLANK_HEIGHT", "\"low\" or \"high\", for the two blank additions"),
        ("DISPENSE_RATE", "flow-rate multiplier for the 20 uL dose; fixed for "
                          "the whole pilot"),
        ("ASPIRATE_RATE", "flow-rate multiplier for small draws and mixing"),
        ("BULK_RATE", "flow-rate multiplier for buffer transfers"),
        ("REMOVE_Z", "mm above the receiving well floor when pulling spent "
                     "medium; must be under the liquid surface"),
        ("SUBMERGE", "mm below a believed surface that a tip aims for"),
        ("DISPENSE_FROM_TOP", "mm relative to the rim for bulk dispensing, "
                              "negative"),
        ("PREP_MIX_UL", "stroke size when mixing a prep well; under half the "
                        "well's contents"),
        ("PREP_MIX_REPS", "strokes per prep well"),
    ] if globals()[n] is None]
    if unset:
        raise RuntimeError(
            "%d setting(s) in the TO BE SET block are still blank. Fill them "
            "in at the top of this file:\n  - %s"
            % (len(unset), "\n  - ".join("%-18s %s" % (n, why)
                                         for n, why in unset)))

    say = protocol.comment

    # ---- Deck ---------------------------------------------------------------
    recv = protocol.load_labware(RECEIVING_PLATE, SLOT_RECEIVING)
    prep = protocol.load_labware(PREP_PLATE, SLOT_PREP)
    tubes = protocol.load_labware(TUBE_RACK, SLOT_TUBES)
    reservoir = protocol.load_labware(RESERVOIR, SLOT_RESERVOIR)
    waste = protocol.load_labware(WASTE_LABWARE, SLOT_WASTE)
    rack300 = protocol.load_labware(TIPS_300, SLOT_TIPS_300)
    rack20 = protocol.load_labware(TIPS_20, SLOT_TIPS_20)
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=[rack300])
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=[rack20])

    # ---- Derived layout -----------------------------------------------------
    prep_dye = {r: "%s%d" % (r, PREP_DYE_COL) for r in PREP_ROWS}
    prep_lipo = {r: "%s%d" % (r, PREP_LIPO_COL) for r in PREP_ROWS}
    blank_dye = "%s%d" % (PREP_BLANK_ROW, PREP_DYE_COL)
    blank_lipo = "%s%d" % (PREP_BLANK_ROW, PREP_LIPO_COL)

    all_dye_wells = [prep_dye[r] for r in PREP_ROWS] + [blank_dye]
    all_lipo_wells = [prep_lipo[r] for r in PREP_ROWS] + [blank_lipo]

    # Every well the robot exchanges medium in: the dosed wells, the four hand
    # references, and the two that get the exchange and nothing else.
    exchange_wells = []
    for row in RECEIVING_MAP:
        exchange_wells += [w for w, _ in row["fresh"]]
        exchange_wells += [row["pair"][0], row["pair"][1]]
        exchange_wells.append(row["hand"])
    exchange_wells += BLANK_TARGETS + EXCHANGE_ONLY
    n_exchange = len(exchange_wells)

    # Every 20 uL addition the robot makes, in the order it makes them.
    # (source prep well, destination, height name, new tip, label)
    additions = []
    for row in RECEIVING_MAP:
        src = row["source"]
        for w, h in row["fresh"]:
            additions.append((src, w, h, True, "fresh tip"))
        first, second, h = row["pair"]
        additions.append((src, first, h, True, "pair 1 of 2"))
        additions.append((src, second, h, False, "pair 2 of 2, same tip"))
    for w in BLANK_TARGETS:
        additions.append((blank_dye, w, BLANK_HEIGHT, True, "blank"))
    n_additions = len(additions)

    hand_additions = [(row["source"], row["hand"]) for row in RECEIVING_MAP]
    n_hand = len(hand_additions)

    heights = {"low": LOW_DISPENSE_Z, "high": HIGH_DISPENSE_Z}

    # ---- Volumes, all derived ----------------------------------------------
    n_batches = len(PREP_ROWS)
    batch_total = round(DYE_UL + DYE_OPTIMEM_UL + COMBINE_UL, 2)

    prefill_total = START_MEDIUM_UL * n_exchange if PREFILL_EMPTY_PLATE else 0.0
    fresh_total = FRESH_MEDIUM_UL * n_exchange + prefill_total
    fresh_pour = fresh_total * EXCESS

    optimem_total = (DYE_OPTIMEM_UL + LIPO_OPTIMEM_UL) * (n_batches + 1)
    optimem_pour = optimem_total * EXCESS

    waste_total = REMOVE_UL * n_exchange

    dye_draw = DYE_UL * n_batches                  # fluorescein, 4 batches
    vehicle_draw = DYE_UL                          # blank row only
    lipo_draw = LIPO_UL * (n_batches + 1)          # every column-8 well

    def roundup(v, step):
        return math.ceil(v / step) * step

    dye_load = roundup(dye_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    vehicle_load = roundup(vehicle_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(lipo_draw + TUBE_DEAD, TUBE_LOAD_STEP)

    # ---- Reservoir: how many channels, and how much in each ----------------
    res_well = reservoir[FRESH_CHANNELS[0]]
    if getattr(res_well, "diameter", None):
        res_area = math.pi * (res_well.diameter / 2.0) ** 2
    else:
        res_area = res_well.length * res_well.width
    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel_usable = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        """How many channels this liquid needs, and what to pour in each."""
        n = max(1, int(math.ceil(total / per_channel_usable)))
        n = min(n, max(1, len(available)))
        want = roundup(total / n + res_dead, 500)
        return n, min(RESERVOIR_FILL_MAX, want)

    n_fresh_ch, fresh_load = channel_plan(fresh_pour, FRESH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_pour, OPTIMEM_CHANNELS)
    fresh_used = FRESH_CHANNELS[:n_fresh_ch]
    optimem_used = OPTIMEM_CHANNELS[:n_optimem_ch]

    # ---- Belief about what is in every vessel ------------------------------
    tube_level = {TUBE_DYE: dye_load, TUBE_VEHICLE: vehicle_load,
                  TUBE_LIPO: lipo_load}
    res_level = {ch: fresh_load for ch in fresh_used}
    res_level.update({ch: optimem_load for ch in optimem_used})
    prep_level = {w: 0.0 for w in all_dye_wells + all_lipo_wells}
    waste_level = [0.0]

    # ---- Geometry, read off the labware rather than assumed ----------------
    def plate_geometry(labware):
        w = labware["A1"]
        if getattr(w, "diameter", None):
            r = w.diameter / 2.0
            return math.pi * r ** 2, w.depth, w.max_volume, r
        r = min(w.length, w.width) / 2.0
        return w.length * w.width, w.depth, w.max_volume, r

    recv_area, recv_depth, recv_max, recv_r = plate_geometry(recv)
    prep_area, prep_depth, prep_max, prep_r = plate_geometry(prep)

    surface_exchanged = FRESH_MEDIUM_UL / recv_area        # mm up the well
    surface_dosed = (FRESH_MEDIUM_UL + DOSE_UL) / recv_area
    prep_surface_full = batch_total / prep_area

    def prep_z(ul):
        """Where to aim in a flat-bottomed plate well, given what we believe
        it holds. The Eppendorf helper in the old file assumed a Safe-Lock
        cone and is simply wrong here: a cone puts the first 320 uL in 17 mm,
        a 96-well flat bottom puts it in about 8. Surface is volume over area,
        and the tip aims SUBMERGE below it."""
        if ul <= 0:
            return MIN_Z
        return max(MIN_Z, ul / prep_area - SUBMERGE)

    def tube_z(ul):
        """1.5 mL Safe-Lock cone, for the three source tubes only."""
        if ul <= 0:
            return MIN_Z
        if ul <= EP_CONE_UL:
            surface = EP_CONE_MM * (ul / EP_CONE_UL) ** (1.0 / 3.0)
        else:
            surface = EP_CONE_MM + (ul - EP_CONE_UL) / EP_BARREL_UL_PER_MM
        return max(MIN_Z, surface - SUBMERGE)

    def res_z(ul):
        """Flat, wide floor: surface is volume over area."""
        if ul <= 0:
            return MIN_Z
        return max(MIN_Z, ul / res_area - SUBMERGE)

    def split_equal(volume, cap):
        """Equal loads, not a full load and a crumb, so the whole transfer is
        metered by one part of the pipette's range."""
        if volume <= 0:
            return []
        n = max(1, int(math.ceil(volume / cap)))
        return [volume / n] * n

    # ---- Tip accounting ----------------------------------------------------
    # P300: one tip each for prefill, removal, fresh medium and Opti-MEM -
    # every one of those either dispenses from above or never goes near the
    # reservoir - plus one per arm transfer, which does enter a prep well.
    tips300 = ((1 if PREFILL_EMPTY_PLATE else 0) + 1 + 1 + 1
               + (n_batches + 1))
    # P20: one per column-8 well, one per column-2 well, and delivery.
    deliver_tips = sum(1 for a in additions if a[3])
    tips20 = (n_batches + 1) + (n_batches + 1) + deliver_tips

    # ---- Preflight. Fail now, not halfway through a plate. -----------------
    positions = [TUBE_DYE, TUBE_VEHICLE, TUBE_LIPO]
    tube_clash = sorted({x for x in positions if positions.count(x) > 1})
    res_clash = sorted(set(FRESH_CHANNELS) & set(OPTIMEM_CHANNELS))
    prep_clash = sorted({w for w in all_dye_wells + all_lipo_wells
                         if (all_dye_wells + all_lipo_wells).count(w) > 1})
    recv_clash = sorted({w for w in exchange_wells if exchange_wells.count(w) > 1})
    dosed = [a[1] for a in additions] + [h[1] for h in hand_additions]
    dose_clash = sorted({w for w in dosed if dosed.count(w) > 1})

    recv_names = {w.well_name for w in recv.wells()}
    prep_names = {w.well_name for w in prep.wells()}
    off_plate = sorted(set(exchange_wells) - recv_names)
    off_prep = sorted(set(all_dye_wells + all_lipo_wells) - prep_names)

    per_batch_used = DOSE_UL * (ADDITIONS_PER_BATCH + HAND_ADDITIONS_PER_BATCH)
    batch_demand = {}
    for src, _, _, _, _ in additions:
        batch_demand[src] = batch_demand.get(src, 0.0) + DOSE_UL
    for src, _ in hand_additions:
        batch_demand[src] = batch_demand.get(src, 0.0) + DOSE_UL

    problems = []
    for ok, msg in [
        (not tube_clash,
         "A tube position is assigned twice: %s" % ", ".join(tube_clash)),
        (not res_clash,
         "A reservoir channel is assigned to both liquids: %s. Fresh medium and "
         "Opti-MEM must not share a channel." % ", ".join(res_clash)),
        (not prep_clash,
         "A prep well is assigned twice: %s" % ", ".join(prep_clash)),
        (not recv_clash,
         "A receiving well is exchanged twice: %s" % ", ".join(recv_clash)),
        (not dose_clash,
         "A receiving well is dosed twice: %s" % ", ".join(dose_clash)),
        (not off_plate,
         "Receiving well(s) not on %s: %s" % (RECEIVING_PLATE, ", ".join(off_plate))),
        (not off_prep,
         "Prep well(s) not on %s: %s" % (PREP_PLATE, ", ".join(off_prep))),

        # ---- The counts this pilot is defined by --------------------------
        (n_exchange == 24,
         "The map exchanges %d wells, not the 24 this pilot is built around. "
         "Check RECEIVING_MAP, BLANK_TARGETS and EXCHANGE_ONLY." % n_exchange),
        (n_additions == 18,
         "The map makes %d robot additions, not 18. Check RECEIVING_MAP and "
         "BLANK_TARGETS." % n_additions),
        (n_hand == 4,
         "The map leaves %d hand references, not 4." % n_hand),
        (n_additions + n_hand == 22,
         "%d wells would end with a 20 uL addition, not 22."
         % (n_additions + n_hand)),

        # ---- Pipette ranges ----------------------------------------------
        (P20_MIN <= DOSE_UL <= P20_DELIVERY_CAP,
         "A %.1f uL dose is outside the P20's %.1f-%.1f uL delivery range. The "
         "P20 is the only pipette here that can meter it, and the dose must not "
         "be split." % (DOSE_UL, P20_MIN, P20_DELIVERY_CAP)),
        (DOSE_UL <= P20_DELIVERY_CAP,
         "A %.1f uL dose would be split across %d aspirations, so there is no "
         "single release height to measure. Raise P20_DELIVERY_CAP only if the "
         "pipette can really carry it."
         % (DOSE_UL, int(math.ceil(DOSE_UL / P20_DELIVERY_CAP)))),
        (DYE_UL >= P20_MIN,
         "The %.2f uL dye draw is under the P20 minimum of %.1f uL. Dilute the "
         "stock and raise DYE_UL." % (DYE_UL, P20_MIN)),
        (LIPO_UL >= P20_MIN,
         "The %.2f uL mock Lipofectamine draw is under the P20 minimum of %.1f uL."
         % (LIPO_UL, P20_MIN)),
        (COMBINE_UL >= P300_MIN,
         "The %.1f uL arm transfer is under the P300's %.0f uL floor; it would "
         "have to go on the P20 in %d loads."
         % (COMBINE_UL, P300_MIN, len(split_equal(COMBINE_UL, P20_CAP)))),
        (REMOVE_UL >= P300_MIN and FRESH_MEDIUM_UL >= P300_MIN,
         "Removal (%.0f uL) and fresh medium (%.0f uL) are metered by the P300, "
         "whose floor is %.0f uL." % (REMOVE_UL, FRESH_MEDIUM_UL, P300_MIN)),
        (not PREFILL_EMPTY_PLATE or START_MEDIUM_UL >= P300_MIN,
         "The prefill is %.0f uL a well, under the P300's %.0f uL floor."
         % (START_MEDIUM_UL, P300_MIN)),
        (PREP_MIX_UL <= P300_CAP and PREP_MIX_UL >= P300_MIN,
         "A %.0f uL mixing stroke is outside the P300's %.0f-%.0f uL range."
         % (PREP_MIX_UL, P300_MIN, P300_CAP)),
        (PREP_MIX_UL <= batch_total * 0.5,
         "A %.0f uL stroke in a %.1f uL well draws more than half of it; the "
         "tip would run dry. Lower PREP_MIX_UL." % (PREP_MIX_UL, batch_total)),

        # ---- Vessel capacity ---------------------------------------------
        (batch_total <= prep_max,
         "A finished batch is %.1f uL, over the %.0f uL prep well."
         % (batch_total, prep_max)),
        (DYE_UL + DYE_OPTIMEM_UL <= prep_max and
         LIPO_UL + LIPO_OPTIMEM_UL <= prep_max,
         "An arm (%.1f or %.1f uL) is over the %.0f uL prep well."
         % (DYE_UL + DYE_OPTIMEM_UL, LIPO_UL + LIPO_OPTIMEM_UL, prep_max)),
        (COMBINE_UL <= LIPO_UL + LIPO_OPTIMEM_UL,
         "The transfer takes %.1f uL out of a column-%d well holding only "
         "%.1f uL." % (COMBINE_UL, PREP_LIPO_COL, LIPO_UL + LIPO_OPTIMEM_UL)),
        (FRESH_MEDIUM_UL + DOSE_UL <= recv_max,
         "%.0f uL of medium plus a %.0f uL dose is over the %.0f uL receiving "
         "well." % (FRESH_MEDIUM_UL, DOSE_UL, recv_max)),
        (max(batch_demand.values()) <= batch_total - 1.0,
         "A prep well is asked for %.1f uL but only %.1f uL is made in it."
         % (max(batch_demand.values()), batch_total)),
        (abs(per_batch_used - DOSE_UL * (ADDITIONS_PER_BATCH
                                         + HAND_ADDITIONS_PER_BATCH)) < 1e-6
         and per_batch_used <= batch_total,
         "Each batch is drawn on for %.0f uL of the %.1f uL made."
         % (per_batch_used, batch_total)),
        (dye_draw + TUBE_DEAD <= TUBE_MAX and lipo_draw + TUBE_DEAD <= TUBE_MAX,
         "A source tube would need more than %.0f uL." % TUBE_MAX),
        (waste_total <= WASTE_MAX,
         "The run sends %.1f mL to waste, over the %.1f mL trough."
         % (waste_total / 1000.0, WASTE_MAX / 1000.0)),
        (per_channel_usable > 0,
         "A channel of %s holds %.1f mL to the working fill but needs %.2f mL "
         "just to reach %.1f mm of depth: too shallow to aim into."
         % (RESERVOIR, RESERVOIR_FILL_MAX / 1000.0, res_dead / 1000.0,
            RESERVOIR_MIN_DEPTH)),
        (n_fresh_ch <= len(FRESH_CHANNELS),
         "Fresh medium needs %d channels, %d assigned."
         % (n_fresh_ch, len(FRESH_CHANNELS))),
        (n_optimem_ch <= len(OPTIMEM_CHANNELS),
         "Opti-MEM needs %d channels, %d assigned."
         % (n_optimem_ch, len(OPTIMEM_CHANNELS))),
        (fresh_load - res_dead >= max(START_MEDIUM_UL, FRESH_MEDIUM_UL),
         "One aspiration takes %.0f uL but only %.0f uL sits above the %.0f uL "
         "floor of a fresh-medium channel."
         % (max(START_MEDIUM_UL, FRESH_MEDIUM_UL), fresh_load - res_dead,
            res_dead)),
        (optimem_load - res_dead >= LIPO_OPTIMEM_UL,
         "One aspiration takes %.0f uL but only %.0f uL sits above the %.0f uL "
         "floor of an Opti-MEM channel."
         % (LIPO_OPTIMEM_UL, optimem_load - res_dead, res_dead)),
        (fresh_load / res_area <= res_well.depth - 1.0,
         "%.2f mL stands %.1f mm deep in a channel only %.1f mm tall."
         % (fresh_load / 1000.0, fresh_load / res_area, res_well.depth)),

        # ---- Heights ------------------------------------------------------
        (0.0 < LOW_DISPENSE_Z <= recv_depth - 1.0,
         "LOW_DISPENSE_Z is %.2f mm; the receiving well is %.2f mm deep."
         % (LOW_DISPENSE_Z, recv_depth)),
        (0.0 < HIGH_DISPENSE_Z <= recv_depth - 1.0,
         "HIGH_DISPENSE_Z is %.2f mm; the receiving well is %.2f mm deep."
         % (HIGH_DISPENSE_Z, recv_depth)),
        (HIGH_DISPENSE_Z > LOW_DISPENSE_Z,
         "HIGH_DISPENSE_Z (%.2f mm) is not above LOW_DISPENSE_Z (%.2f mm), so "
         "the pilot compares nothing."
         % (HIGH_DISPENSE_Z, LOW_DISPENSE_Z)),
        (BLANK_HEIGHT in heights,
         "BLANK_HEIGHT is %r; it must be \"low\" or \"high\"." % BLANK_HEIGHT),
        (REMOVE_Z < surface_exchanged,
         "REMOVE_Z is %.2f mm but the medium only stands %.2f mm deep, so the "
         "removal tip would start above the liquid."
         % (REMOVE_Z, START_MEDIUM_UL / recv_area)),
        (prep_surface_full > SUBMERGE * 0.5,
         "A finished batch stands only %.2f mm deep in a prep well, too shallow "
         "to aim a tip under. Use a narrower prep plate."
         % prep_surface_full),

        # ---- An empty well is a stop, not a warning ----------------------
        (PREFILL_EMPTY_PLATE or START_MEDIUM_UL > 0,
         "PREFILL_EMPTY_PLATE is False and START_MEDIUM_UL is %.0f, so the "
         "removal step would draw from dry wells." % START_MEDIUM_UL),

        # ---- Tips ---------------------------------------------------------
        (tips300 <= 96,
         "Need %d P300 tips, one rack holds 96. Add a rack slot." % tips300),
        (tips20 <= 96,
         "Need %d P20 tips, one rack holds 96. Add a rack slot." % tips20),
    ]:
        if not ok:
            problems.append(msg)

    if problems:
        raise RuntimeError("Configuration problems:\n  - "
                           + "\n  - ".join(problems))

    # ---- Notes worth reading, not reasons to stop --------------------------
    notes = []
    notes.append(
        "Heights: you have set low = %.2f mm and high = %.2f mm. After the "
        "exchange the medium stands %.2f mm up a %.2f mm well, and %.2f mm once "
        "the dose is in. Low is %s the medium surface and high is %s it."
        % (LOW_DISPENSE_Z, HIGH_DISPENSE_Z, surface_exchanged, recv_depth,
           surface_dosed,
           "below" if LOW_DISPENSE_Z < surface_exchanged else "above",
           "below" if HIGH_DISPENSE_Z < surface_exchanged else "clear of"))
    if LOW_DISPENSE_Z < surface_exchanged:
        notes.append(
            "At %.2f mm the low dispense puts the tip INTO the medium. That is "
            "a legitimate thing to pilot, but on a reuse pair the same tip then "
            "goes back to the prep well, so plate liquid can reach the batch. "
            "Set LOW_DISPENSE_Z above %.2f mm if you want the tip to stay dry."
            % (LOW_DISPENSE_Z, surface_exchanged))
    else:
        notes.append(
            "Both heights are clear of the %.2f mm medium surface, so no tip "
            "touches plate liquid and a reuse pair carries nothing back to its "
            "prep well." % surface_exchanged)
    notes.append(
        "Dose: %.1f uL as ONE aspiration and ONE centred dispense, no air gap, "
        "no touch-off in the receiving well, no mixing after. The delivery cap "
        "is %.1f uL, so nothing splits." % (DOSE_UL, P20_DELIVERY_CAP))
    notes.append(
        "Batches: %d independent dye batches plus one blank, %.1f uL each from "
        "the same fluorescein tube. Each is drawn on for %d robot additions and "
        "%d hand reference, %.0f uL of the %.1f uL made; the rest is what lets "
        "the last draw be a full one."
        % (n_batches, batch_total, ADDITIONS_PER_BATCH,
           HAND_ADDITIONS_PER_BATCH, per_batch_used, batch_total))
    notes.append(
        "Prep geometry is the plate's, not the old Eppendorf model: a finished "
        "batch stands %.2f mm deep over a %.1f mm2 floor, and the tip aims "
        "%.1f mm under whatever surface is believed to be there. The Safe-Lock "
        "cone helper is still here, and is used only for the three source tubes."
        % (prep_surface_full, prep_area, SUBMERGE))
    notes.append(
        "Spent medium never meets the clean reservoir: the removal tip sees "
        "only receiving wells and the waste trough, and is binned before the "
        "fresh-buffer tip is picked up. The fresh tip dispenses %.1f mm below "
        "the rim and touches nothing." % abs(DISPENSE_FROM_TOP))
    notes.append(
        "Reservoir: fresh medium in %s, Opti-MEM in %s. Both are clear buffer "
        "in this pilot and they still never share a channel, because on the "
        "cells run they are different liquids."
        % (", ".join(fresh_used), ", ".join(optimem_used)))
    if PREFILL_EMPTY_PLATE:
        notes.append(
            "PREFILL_EMPTY_PLATE is True: the plate arrives dry, the robot lays "
            "down %.0f uL in each of the %d wells, then exchanges it. That is "
            "%.2f mL of fresh buffer against %.2f mL if the wells arrive filled."
            % (START_MEDIUM_UL, n_exchange, fresh_total / 1000.0,
               (fresh_total - prefill_total) / 1000.0))
    else:
        notes.append(
            "PREFILL_EMPTY_PLATE is False: the %d wells must already hold "
            "%.0f uL of clear buffer when the run starts. The robot cannot see "
            "whether they do, and the removal step assumes it."
            % (n_exchange, START_MEDIUM_UL))

    # ---- What to load -------------------------------------------------------
    say("=" * 74)
    say("DYE-AND-BUFFER 96-WELL PILOT  |  %d wells exchanged, %d robot "
        "additions of %.0f uL, %d by hand"
        % (n_exchange, n_additions, DOSE_UL, n_hand))
    say("PIPETTES: %s on %s, %s on %s" % (P300, P300_MOUNT, P20, P20_MOUNT))
    say("DECK: receiving plate S%d, prep plate S%d, tubes S%d, reservoir S%d, "
        "waste S%d, tips S%d (300) and S%d (20)"
        % (SLOT_RECEIVING, SLOT_PREP, SLOT_TUBES, SLOT_RESERVOIR, SLOT_WASTE,
           SLOT_TIPS_300, SLOT_TIPS_20))
    say("-" * 74)
    # Every position is printed with its slot. Four labware on this deck have a
    # well called A1, and a bare "A1" in a load list is how the dye ends up in
    # the wrong vessel.
    say("LOAD, 1.5 mL rack in slot %d:" % SLOT_TUBES)
    say("  S%d:%-4s mock Lipofectamine stock (clear), %.0f uL  (uses %.1f)"
        % (SLOT_TUBES, TUBE_LIPO, lipo_load, lipo_draw))
    say("  S%d:%-4s blank vehicle (clear), %.0f uL  (uses %.1f)"
        % (SLOT_TUBES, TUBE_VEHICLE, vehicle_load, vehicle_draw))
    say("  S%d:%-4s fluorescein stock, %.0f uL  (uses %.1f) - the only dye here"
        % (SLOT_TUBES, TUBE_DYE, dye_load, dye_draw))
    say("  All other rack positions: LEAVE EMPTY.")
    say("-" * 74)
    say("LOAD, %s in slot %d:" % (RESERVOIR, SLOT_RESERVOIR))
    remaining = fresh_total
    for ch in fresh_used:
        takes = min(remaining, fresh_load - res_dead)
        say("  S%d:%-4s FRESH MEDIUM substitute (clear buffer), %.0f uL  "
            "(run draws %.0f; %.0f uL unreachable)"
            % (SLOT_RESERVOIR, ch, fresh_load, takes, res_dead))
        remaining -= takes
    remaining = optimem_total
    for ch in optimem_used:
        takes = min(remaining, optimem_load - res_dead)
        say("  S%d:%-4s OPTI-MEM substitute (clear buffer), %.0f uL  "
            "(run draws %.0f; %.0f uL unreachable)"
            % (SLOT_RESERVOIR, ch, optimem_load, takes, res_dead))
        remaining -= takes
    unused = ([c for c in FRESH_CHANNELS if c not in fresh_used]
              + [c for c in OPTIMEM_CHANNELS if c not in optimem_used])
    if unused:
        say("  LEAVE EMPTY: %s"
            % ", ".join("S%d:%s" % (SLOT_RESERVOIR, c) for c in unused))
    say("-" * 74)
    say("WASTE, %s in slot %d: EMPTY. The run sends %.2f mL to it."
        % (WASTE_LABWARE, SLOT_WASTE, waste_total / 1000.0))
    say("-" * 74)
    say("PREP PLATE, %s in slot %d: EMPTY. The robot fills it."
        % (PREP_PLATE, SLOT_PREP))
    for r in PREP_ROWS:
        say("  S%d:%-4s %.1f uL dye arm -> finished batch %.1f uL   "
            "(from S%d:%s, %.1f uL)"
            % (SLOT_PREP, prep_dye[r], DYE_UL + DYE_OPTIMEM_UL, batch_total,
               SLOT_PREP, prep_lipo[r], LIPO_UL + LIPO_OPTIMEM_UL))
    say("  S%d:%-4s blank batch %.1f uL (vehicle, no fluorescein)   "
        "(from S%d:%s)"
        % (SLOT_PREP, blank_dye, batch_total, SLOT_PREP, blank_lipo))
    say("-" * 74)
    say("RECEIVING PLATE, %s in slot %d: %s"
        % (RECEIVING_PLATE, SLOT_RECEIVING,
           "EMPTY - the robot prefills it" if PREFILL_EMPTY_PLATE
           else "%.0f uL clear buffer in each of the %d assigned wells, already "
                "there" % (START_MEDIUM_UL, n_exchange)))
    # Sorted by row then column: a load list is read against the plate, not
    # against the order the robot happens to work in.
    say("  Exchanged (%d): %s"
        % (n_exchange, ", ".join(sorted(exchange_wells,
                                        key=lambda w: (w[0], int(w[1:]))))))
    say("-" * 74)
    say("WELL MAP - every 20 uL addition, in the order it happens:")
    say("  %-6s %-6s %-6s %-6s %s"
        % ("well", "source", "height", "mm", "tip"))
    for src, dest, h, new_tip, label in additions:
        say("  %-6s %-6s %-6s %-6.2f %s"
            % ("S%d:%s" % (SLOT_RECEIVING, dest), "S%d:%s" % (SLOT_PREP, src),
               h, heights[h], label))
    say("  --- by hand, after the run ---")
    for src, dest in hand_additions:
        say("  %-6s %-6s %-6s %-6s %s"
            % ("S%d:%s" % (SLOT_RECEIVING, dest), "S%d:%s" % (SLOT_PREP, src),
               "-", "-", "YOU pipette %.0f uL" % DOSE_UL))
    say("  --- exchange only, no addition ---")
    say("  %s" % ", ".join("S%d:%s" % (SLOT_RECEIVING, w) for w in EXCHANGE_ONLY))
    say("-" * 74)
    say("Buffer: %.2f mL fresh medium substitute, %.2f mL Opti-MEM substitute, "
        "%.2f mL to waste."
        % (fresh_total / 1000.0, optimem_total / 1000.0, waste_total / 1000.0))
    say("Tips: %d P20, %d P300." % (tips20, tips300))
    for n in notes:
        say("NOTE: %s" % n)
    if DRY_RUN:
        say("DRY RUN: tips returned to the rack")
    say("=" * 74)

    # ---- Helpers ------------------------------------------------------------
    def done(pip):
        pip.return_tip() if DRY_RUN else pip.drop_tip()

    def res_take(pip, volume, channels):
        """Draw from one of this liquid's own channels, aimed under the surface
        we believe is there, and never from the other liquid's channels."""
        ch = next((c for c in channels
                   if res_level[c] - res_dead >= volume - 0.05), None)
        if ch is None:
            raise RuntimeError(
                "No channel in %s can give %.1f uL above its %.2f mL floor. "
                "Pour more, or assign another channel."
                % (", ".join(channels), volume, res_dead / 1000.0))
        after = res_level[ch] - volume
        pip.aspirate(volume, reservoir[ch].bottom(res_z(after)), rate=BULK_RATE)
        res_level[ch] = after
        return ch

    def bulk_into_plate(pip, labware, well_name, volume, channels, levels=None):
        """Buffer into a plate well, dispensed from just below the rim so the
        tip never touches what is already there. One tip serves any number of
        wells because of that."""
        for this in split_equal(volume, P300_CAP):
            res_take(pip, this, channels)
            pip.dispense(this, labware[well_name].top(DISPENSE_FROM_TOP),
                         rate=BULK_RATE)
            pip.blow_out(labware[well_name].top(DISPENSE_FROM_TOP))
            if levels is not None:
                levels[well_name] += this

    def draw_tube(pip, name, volume):
        """Out of a source tube, aimed just under the surface, then touched off
        so the film on the outside of the tip does not ride into a 71 uL arm."""
        after = tube_level[name] - volume
        if after < -0.05:
            raise RuntimeError("Tube %s: asked for %.2f uL, %.2f believed left."
                               % (name, volume, tube_level[name]))
        pip.aspirate(volume, tubes[name].bottom(tube_z(after)),
                     rate=ASPIRATE_RATE)
        if not DRY_RUN:
            protocol.delay(seconds=1)   # let the liquid finish climbing the tip
        pip.touch_tip(tubes[name], v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        tube_level[name] = after

    def prep_mix(pip, well_name, reps=PREP_MIX_REPS):
        volume = min(PREP_MIX_UL, prep_level[well_name] * 0.5)
        if volume < P300_MIN:
            volume = min(P300_MIN, prep_level[well_name] * 0.8)
        if volume < 1.0:
            return
        for _ in range(reps):
            pip.aspirate(volume, prep[well_name].bottom(MIN_Z),
                         rate=ASPIRATE_RATE)
            pip.dispense(volume, prep[well_name].bottom(
                prep_z(prep_level[well_name])), rate=ASPIRATE_RATE)

    # =========================================================================
    # 1. Medium exchange. Optional prefill, then out to waste, then fresh in.
    # =========================================================================
    if PREFILL_EMPTY_PLATE:
        say(">> 1a. Prefill: %.0f uL into each of %d dry wells, one tip"
            % (START_MEDIUM_UL, n_exchange))
        p300.pick_up_tip()
        for w in exchange_wells:
            bulk_into_plate(p300, recv, w, START_MEDIUM_UL, fresh_used)
        done(p300)
    else:
        say(">> 1a. No prefill: the %d wells already hold %.0f uL"
            % (n_exchange, START_MEDIUM_UL))

    say(">> 1b. Removing %.0f uL from %d well(s) to waste in S%d, ONE dedicated "
        "tip that never sees the reservoir"
        % (REMOVE_UL, n_exchange, SLOT_WASTE))
    p300.pick_up_tip()
    for w in exchange_wells:
        for this in split_equal(REMOVE_UL, P300_CAP):
            p300.aspirate(this, recv[w].bottom(REMOVE_Z), rate=ASPIRATE_RATE)
            p300.dispense(this, waste["A1"].top(-5.0), rate=BULK_RATE)
            p300.blow_out(waste["A1"].top(-5.0))
            waste_level[0] += this
    done(p300)       # binned here, before any clean tip is picked up

    say(">> 1c. Fresh buffer: %.0f uL into each of %d well(s), one clean tip "
        "from channels %s" % (FRESH_MEDIUM_UL, n_exchange, ", ".join(fresh_used)))
    p300.pick_up_tip()
    for w in exchange_wells:
        bulk_into_plate(p300, recv, w, FRESH_MEDIUM_UL, fresh_used)
    done(p300)

    # =========================================================================
    # 2. Preparation plate: Opti-MEM into both arms of every batch.
    #    One tip, because it only ever dispenses from above.
    # =========================================================================
    say(">> 2. Opti-MEM substitute into the prep plate: %.0f uL into %s, "
        "%.0f uL into %s"
        % (DYE_OPTIMEM_UL, ", ".join(all_dye_wells),
           LIPO_OPTIMEM_UL, ", ".join(all_lipo_wells)))
    p300.pick_up_tip()
    for w in all_dye_wells:
        bulk_into_plate(p300, prep, w, DYE_OPTIMEM_UL, optimem_used, prep_level)
    for w in all_lipo_wells:
        bulk_into_plate(p300, prep, w, LIPO_OPTIMEM_UL, optimem_used, prep_level)
    done(p300)

    # =========================================================================
    # 3. Mock Lipofectamine into the reagent arms, fresh tip per well so the
    #    five batches stay independent of each other. Mixed on the same tip.
    # =========================================================================
    say(">> 3. Mock Lipofectamine: %.1f uL into each of %s, fresh tip each, "
        "mixed" % (LIPO_UL, ", ".join(all_lipo_wells)))
    for w in all_lipo_wells:
        p20.pick_up_tip()
        draw_tube(p20, TUBE_LIPO, LIPO_UL)
        p20.dispense(LIPO_UL, prep[w].bottom(prep_z(prep_level[w])),
                     rate=ASPIRATE_RATE)
        prep_level[w] += LIPO_UL
        p20.mix(PREP_MIX_REPS, min(P20_CAP, prep_level[w] * 0.4),
                prep[w].bottom(MIN_Z), rate=ASPIRATE_RATE)
        p20.blow_out(prep[w].top(DISPENSE_FROM_TOP))
        done(p20)

    # =========================================================================
    # 4. Fluorescein into the four dye arms, vehicle into the blank. Fresh tip
    #    each: a trace of dye in the blank is the one thing that would make
    #    this pilot unreadable.
    # =========================================================================
    say(">> 4. Fluorescein %.1f uL into %s; vehicle %.1f uL into %s"
        % (DYE_UL, ", ".join(prep_dye[r] for r in PREP_ROWS),
           DYE_UL, blank_dye))
    for r in PREP_ROWS:
        w = prep_dye[r]
        p20.pick_up_tip()
        draw_tube(p20, TUBE_DYE, DYE_UL)
        p20.dispense(DYE_UL, prep[w].bottom(prep_z(prep_level[w])),
                     rate=ASPIRATE_RATE)
        prep_level[w] += DYE_UL
        p20.mix(2, min(P20_CAP, prep_level[w] * 0.4), prep[w].bottom(MIN_Z),
                rate=ASPIRATE_RATE)
        p20.blow_out(prep[w].top(DISPENSE_FROM_TOP))
        done(p20)

    p20.pick_up_tip()
    draw_tube(p20, TUBE_VEHICLE, DYE_UL)
    p20.dispense(DYE_UL, prep[blank_dye].bottom(prep_z(prep_level[blank_dye])),
                 rate=ASPIRATE_RATE)
    prep_level[blank_dye] += DYE_UL
    p20.mix(2, min(P20_CAP, prep_level[blank_dye] * 0.4),
            prep[blank_dye].bottom(MIN_Z), rate=ASPIRATE_RATE)
    p20.blow_out(prep[blank_dye].top(DISPENSE_FROM_TOP))
    done(p20)

    # =========================================================================
    # 5. Combine: the reagent arm into the dye arm of the SAME row, mixed
    #    there. Fresh tip per row, which is what keeps the batches independent.
    # =========================================================================
    say(">> 5. Combining %.1f uL, column %d -> column %d in the same row, "
        "fresh tip per row" % (COMBINE_UL, PREP_LIPO_COL, PREP_DYE_COL))
    for src, dest in ([(prep_lipo[r], prep_dye[r]) for r in PREP_ROWS]
                      + [(blank_lipo, blank_dye)]):
        p300.pick_up_tip()
        for this in split_equal(COMBINE_UL, P300_CAP):
            after = prep_level[src] - this
            if after < -0.05:
                raise RuntimeError(
                    "Prep well %s: asked for %.1f uL, %.1f believed left."
                    % (src, this, prep_level[src]))
            p300.aspirate(this, prep[src].bottom(prep_z(after)),
                          rate=ASPIRATE_RATE)
            prep_level[src] = after
            prep_level[dest] += this
            p300.dispense(this, prep[dest].bottom(prep_z(prep_level[dest])),
                          rate=ASPIRATE_RATE)
        prep_mix(p300, dest)
        p300.blow_out(prep[dest].top(DISPENSE_FROM_TOP))
        done(p300)
        say("   %s -> %s, now %.1f uL" % (src, dest, prep_level[dest]))

    # =========================================================================
    # 6. Delivery. One centred dispense per well: one aspiration, one
    #    dispense, no air gap, no touch-off in the well, no mixing after.
    #    A reuse pair goes back to the same prep well for its second load.
    # =========================================================================
    say(">> 6. Delivering %.0f uL to %d well(s). Centred, single dispense, "
        "fixed speed %.2f." % (DOSE_UL, n_additions, DISPENSE_RATE))
    made = 0
    for src, dest, h, new_tip, label in additions:
        if new_tip:
            p20.pick_up_tip()
        z = heights[h]
        after = prep_level[src] - DOSE_UL
        if after < -0.05:
            raise RuntimeError("Prep well %s: asked for %.1f uL, %.1f believed "
                               "left." % (src, DOSE_UL, prep_level[src]))
        p20.aspirate(DOSE_UL, prep[src].bottom(prep_z(after)),
                     rate=ASPIRATE_RATE)
        prep_level[src] = after
        # Centred: well.bottom(z) is the well's own centre line, so the only
        # thing that varies between the two arms of this pilot is z.
        p20.dispense(DOSE_UL, recv[dest].bottom(z), rate=DISPENSE_RATE)
        made += 1
        say("   %s <- %s at %s (%.2f mm), %s" % (dest, src, h, z, label))
        # The tip is kept for the second half of a reuse pair and binned on the
        # addition that ends it.
        is_last_of_pair = (label != "pair 1 of 2")
        if is_last_of_pair:
            done(p20)

    # =========================================================================
    # 7. Counts, asserted rather than hoped for.
    # =========================================================================
    if made != n_additions:
        raise RuntimeError("Made %d additions, planned %d." % (made, n_additions))
    say("-" * 74)
    say("DONE: %d wells exchanged, %d robot additions of %.0f uL."
        % (n_exchange, made, DOSE_UL))
    say("BY HAND, from the prep plate in slot %d, %.0f uL each:" % (SLOT_PREP,
                                                                    DOSE_UL))
    for src, dest in hand_additions:
        say("   S%d:%-4s <- S%d:%s" % (SLOT_RECEIVING, dest, SLOT_PREP, src))
    say("That brings the plate to %d wells with a %.0f uL addition "
        "(%d robot + %d hand). %s had the exchange only."
        % (made + n_hand, DOSE_UL, made, n_hand, " and ".join(EXCHANGE_ONLY)))
    say("=" * 74)

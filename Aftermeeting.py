"""
siRNA transfection - OT-2, 96-well, high throughput
Team X, MRes SSB Opentrons Hackathon 2026. Client: Maria Weinert, Skene lab.

Supersedes Final.py. Follows the client meeting of 2 December and the
dye-and-buffer height pilot.

WHAT CHANGED, AND WHY

 1. THE RACK IS CAPACITY, NOT A LIST. A1 neat Lipofectamine, A2 the lipid
    master mix (robot fills), A3 water, A4 scrambled. A5 to D6 are twenty
    siRNA working stocks. The run uses as many as the form asks for.

 2. ARMS AND COMPLEXES LIVE IN A PREP PLATE, not in Eppendorfs. Twenty-four
    conditions will not fit in twenty-four tubes alongside their sources, and
    a plate is the only shape that survives a library. Use a V-BOTTOM: it is
    visually unmistakable from the flat-bottom cells plate next to it, and if
    anything sediments over the incubation a V concentrates it where the tip
    sits, where a flat floor spreads it into a film you cannot recover.

 3. THE MEDIUM IS CHANGED BEFORE THE COMPLEX ARRIVES, and by default during
    the incubation rather than before preparation. The complexes form in the
    prep plate either way; using that dead time takes the cells off the
    incubator for about twenty minutes instead of fifty. Set
    MEDIUM_CHANGE_FIRST for the client's original order.

    YOU SET THE FINAL VOLUME, NOT THE TOP-UP. How much medium a tip can get
    out of a well is fixed by REMOVE_Z and the well's own floor area, so the
    residue is not a free parameter - it is REMOVE_Z x area, and the protocol
    computes it. You say what you want left on the cells and it works out the
    top-up. (An earlier draft took REMOVE_Z and the residue as two independent
    settings, which let them contradict: 1 mm over a 37 mm2 floor leaves 37 uL,
    not whatever you typed.)

 4. DELIVERY IS ONE DROP. At one release per well a 20 uL dose is above the
    pendant-drop threshold and falls on its own, so the tip stays above the
    rim and never touches the plate or its liquid. That is what makes one tip
    per condition defensible, and it means the release height does not depend
    on knowing the well volume exactly.

    The dose is held at 20 uL or less so it is ONE aspiration. A 20.4 uL dose
    becomes two loads of 10.2, back under the pendant-drop threshold.

 5. COMPLEXES ARE DRAWN FROM THE FLOOR, not from under the surface. Aiming
    below a believed surface keeps the tip dry but takes depleted supernatant
    if anything has settled. Clean liquids are still drawn under the surface;
    anything holding a complex is drawn at the floor and touched off on the
    way out to pay for it.

 6. EVERY ASPIRATION OF A CRITICAL LIQUID TOUCHES OFF.

 7. NO siRNA DILUTION STEP. Working stocks only - but the stock still has to
    arrive at a workable concentration. The preflight refuses the run when the
    draw falls under the P20's floor and says what concentration would fix it.

 8. TWO SEPARATE RESERVOIR POOLS, at opposite ends of the trough, never
    sharing a channel.

 9. THE PLATE MAP IS RANDOMISED BY DEFAULT. Delivery of seventy-odd wells on
    one channel takes about twenty minutes, so the last complex is twice the
    age of the first. Column-ordered, that age tracks condition number exactly
    and a scheduling artefact reads as a dose-response. The seed is printed.

WHO DOES WHAT follows from the volume, not from the phase:

    P300   bulk Opti-MEM into the prep plate, the master mix and its
           homogenising, distributing the mix, medium removal and refill
    P20    siRNA, water, neat Lipofectamine, and every dose

Nothing here runs on the P20 that the P300 could meter, and the preflight
refuses a configuration that would ask the P300 for less than its floor -
which is what happens at one or two replicates.

THE 8-CHANNEL IS NOT MOUNTED. It would turn twenty minutes of delivery into
three, but there are two mounts and both are spoken for: the P20 single is the
only thing that can draw 5 uL from a 1.5 mL tube at 9 mm pitch, and the P300
single the only thing that can meter 100 uL.

NOT AUTOMATED: cell plating, the 24-96 h incubation, the 16 h medium change.
"""

import math
import random
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "siRNA transfection, 96-well high throughput (P300 + P20)",
    "author": "Team X, MRes SSB 2026",
}

# =============================================================================
# TO BE SET - three values this file cannot work out for itself. All come off
# the dye-and-buffer pilot. The run refuses to start while any is None and
# names the ones missing, so the gantry cannot move on a number nobody chose.
# =============================================================================

# Millimetres RELATIVE TO THE RIM of the destination well for the release.
# Positive is above the rim. The pilot measures this: the smallest clearance
# at which the drop reliably detaches and lands centred.
DELIVER_Z_FROM_TOP = None

# Flow-rate multiplier for the dose. Fixed for the whole study - a run that
# varies the height AND the speed measures two things and resolves neither.
DISPENSE_RATE = None

# Millimetres above the destination well floor when pulling spent medium. Too
# high leaves medium behind, too low scrapes the monolayer. This single number
# also fixes how much is left in the well: REMOVE_Z x the well's floor area.
# The protocol computes that and prints it; you do not set it separately.
REMOVE_Z = None

# =============================================================================
# END OF TO BE SET
# =============================================================================

DRY_RUN = False        # tips returned to the rack, delays skipped
CONFIRMED = False      # set True once the deck and labware are checked

# False: the medium change runs inside the complex incubation, which is dead
# time anyway. True: the client's original order, exchange before preparation.
MEDIUM_CHANGE_FIRST = False
SECONDS_PER_EXCHANGE_WELL = 12.0   # estimate; measure it and correct it
SECONDS_PER_DELIVERY = 15.0
AGE_SPREAD_WARN_MIN = 10.0

RANDOMISE_PLATE = True
RANDOM_SEED = 2026     # printed at the run start; change it per plate

# ---- Labware ----------------------------------------------------------------
CELLS_PLATE = "corning_96_wellplate_360ul_flat"
PREP_PLATE = "corning_96_wellplate_360ul_flat"   # swap for a V-bottom definition
TUBE_RACK = "opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap"
RESERVOIR = "nest_12_reservoir_15ml"
WASTE_LABWARE = "nest_1_reservoir_195ml"
TIPS_300, TIPS_20 = "opentrons_96_tiprack_300ul", "opentrons_96_tiprack_20ul"

# Waste sits directly above the cells plate, so spent medium travels one slot
# up the left column with nothing underneath it. Anywhere else on this deck
# the path crosses the prep plate or a tip rack.
SLOT_CELLS, SLOT_PREP, SLOT_TIPS_20 = 1, 2, 3
SLOT_WASTE, SLOT_RESERVOIR, SLOT_TIPS_300 = 4, 5, 6
SLOT_TUBES = 7
SLOTS_300_EXTRA, SLOTS_20_EXTRA = [], []   # add 8 or 9 if the preflight asks

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Tube rack --------------------------------------------------------------
TUBE_LIPO = "A1"        # neat Lipofectamine, you load
TUBE_MIX = "A2"         # lipid master mix, robot fills
TUBE_WATER = "A3"       # water, or whatever the siRNA is dissolved in
TUBE_SCRAMBLED = "A4"   # scrambled / non-targeting siRNA
SIRNA_POSITIONS = (["A5", "A6"]
                   + ["B%d" % i for i in range(1, 7)]
                   + ["C%d" % i for i in range(1, 7)]
                   + ["D%d" % i for i in range(1, 7)])
MIX_SPLIT_THRESHOLD = 1200.0   # uL; above this the mix claims a spare position

# ---- Reservoir --------------------------------------------------------------
# Opposite ends on purpose: adjacent channels get confused when pouring, and a
# tip aimed slightly off cannot reach a channel five across.
GROWTH_CHANNELS = ["A1", "A2"]
OPTIMEM_CHANNELS = ["A12", "A11"]
RESERVOIR_DEAD = 500.0
RESERVOIR_MIN_DEPTH = 3.0      # mm of liquid the tip needs to aim into
RESERVOIR_FILL_MAX = 14000.0
WASTE_MAX = 150000.0

# ---- Plate map --------------------------------------------------------------
# Conditions run DOWN the rows, eight per block; replicates run ACROSS.
# Starting at column 2 leaves columns 1 and the tail as an evaporation buffer.
FIRST_COLUMN, PREP_FIRST_COLUMN, ROWS_PER_BLOCK = 2, 1, 8

# ---- Volumes ----------------------------------------------------------------
EXCESS = 1.15
PREP_DEAD, TUBE_DEAD, TUBE_MAX, TUBE_LOAD_STEP = 10.0, 15.0, 1500.0, 5.0

# ---- Handling ---------------------------------------------------------------
# The reagent is a cationic lipid: a surfactant that wets the tip wall, foams
# when pushed hard and leaves a film.
ASPIRATE_RATE, BULK_RATE, GENTLE_RATE = 0.4, 1.0, 0.3
SUBMERGE = 2.0              # mm below a believed surface that a tip aims for
DISPENSE_FROM_TOP = -2.0    # mm below the rim for bulk dispensing
MIN_Z = 1.0                 # hard floor; no aim in this file goes lower
TOUCH_SPEED = 20            # mm/s; the 60 default flicks liquid off the tip

# The master mix is turned over properly - it is mixed before any complex
# exists. A complex well is mixed short of full homogeneity, because every
# pass through the orifice is shear.
MIX_PASSES_MIX, MIX_REPS_MAX_MIX = 2.0, 25
MIX_PASSES_CPLX, MIX_REPS_MAX_CPLX = 1.5, 12
MIX_REPS_MIN = 3

# 1.5 mL Safe-Lock cone. SOURCE TUBES ONLY - a plate well is not a cone.
EP_CONE_UL, EP_CONE_MM, EP_BARREL_UL_PER_MM = 320.0, 17.0, 59.4

P20_MIN, P20_MAX = 1.0, 20.0
P300_MIN, P300_MAX = 20.0, 300.0
P20_DELIVERY_CAP = 20.0     # the dose must be ONE aspiration, so not 19.5
P20_CAP, P300_CAP = P20_MAX - 0.5, P300_MAX - 0.5


def add_parameters(parameters):
    """The pre-run form - the experiment, not the bench. Bench calibration is
    in TO BE SET at the top and is set once from the pilot."""
    parameters.add_int(
        variable_name="n_sirna", display_name="Number of siRNAs",
        description="Targeting siRNAs, loaded A5 onward",
        default=20, minimum=1, maximum=20)
    parameters.add_int(
        variable_name="replicates", display_name="Replicate wells per condition",
        default=3, minimum=2, maximum=12)
    parameters.add_float(
        variable_name="sirna_ul", display_name="siRNA per well (uL)",
        description="Of the WORKING STOCK. See the note printed at run start.",
        default=1.3, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(
        variable_name="reagent_ul", display_name="Lipofectamine per well (uL)",
        default=0.2, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(
        variable_name="dose_ul", display_name="Dose per well (uL)",
        description="Total complex onto the cells. One P20 aspiration.",
        default=20.0, minimum=5.0, maximum=20.0, unit="uL")
    parameters.add_float(
        variable_name="well_target_ul", display_name="Medium left on cells (uL)",
        description="What each well holds AFTER the change; the top-up follows",
        default=100.0, minimum=40.0, maximum=300.0, unit="uL")
    parameters.add_float(
        variable_name="arrival_ul", display_name="Medium cells arrive in (uL)",
        default=200.0, minimum=50.0, maximum=350.0, unit="uL")
    parameters.add_int(
        variable_name="stand_min", display_name="Lipid stand time (min)",
        default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(
        variable_name="incubation_min", display_name="Complex incubation (min)",
        default=20, minimum=1, maximum=60, unit="min")
    parameters.add_bool(
        variable_name="use_scrambled", display_name="Scrambled control",
        default=True)
    parameters.add_bool(
        variable_name="use_vehicle", display_name="Water vehicle control",
        default=True)
    parameters.add_bool(
        variable_name="use_reagent_only", display_name="Reagent-only control",
        default=True)
    parameters.add_bool(
        variable_name="use_untreated", display_name="Untransfected control",
        description="Medium change only. No lipid, no siRNA.", default=True)
    parameters.add_bool(
        variable_name="mix_sirna", display_name="Mix after adding siRNA",
        description="Good practice, not crucial", default=True)


def run(protocol: protocol_api.ProtocolContext):
    if not CONFIRMED and not protocol.is_simulating():
        raise RuntimeError("CONFIRMED is False: check the deck and labware first.")

    unset = [(n, why) for n, why in [
        ("DELIVER_Z_FROM_TOP", "mm relative to the destination rim for the "
                               "release; positive is above. From the pilot."),
        ("DISPENSE_RATE", "flow-rate multiplier for the dose"),
        ("REMOVE_Z", "mm above the destination well floor when pulling spent "
                     "medium; also fixes how much is left behind"),
    ] if globals()[n] is None]
    if unset:
        raise RuntimeError(
            "%d setting(s) in the TO BE SET block are still blank. Fill them in "
            "at the top of this file:\n  - %s"
            % (len(unset), "\n  - ".join("%-20s %s" % (n, w) for n, w in unset)))

    p = protocol.params
    say = protocol.comment
    reps = p.replicates

    # ---- Deck ---------------------------------------------------------------
    cells = protocol.load_labware(CELLS_PLATE, SLOT_CELLS)
    prep = protocol.load_labware(PREP_PLATE, SLOT_PREP)
    tubes = protocol.load_labware(TUBE_RACK, SLOT_TUBES)
    reservoir = protocol.load_labware(RESERVOIR, SLOT_RESERVOIR)
    waste = protocol.load_labware(WASTE_LABWARE, SLOT_WASTE)
    racks300 = [protocol.load_labware(TIPS_300, s)
                for s in [SLOT_TIPS_300] + SLOTS_300_EXTRA]
    racks20 = [protocol.load_labware(TIPS_20, s)
               for s in [SLOT_TIPS_20] + SLOTS_20_EXTRA]
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=racks300)
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=racks20)

    def geometry(labware):
        """Floor area, depth and capacity of a well, read off the labware
        rather than assumed, so swapping a definition needs nothing else."""
        w = labware["A1"]
        if getattr(w, "diameter", None):
            return math.pi * (w.diameter / 2.0) ** 2, w.depth, w.max_volume
        return w.length * w.width, w.depth, w.max_volume

    cells_area, cells_depth, cells_max = geometry(cells)
    prep_area, _, prep_max = geometry(prep)
    res_ref = reservoir[GROWTH_CHANNELS[0]]
    res_area = (math.pi * (res_ref.diameter / 2.0) ** 2
                if getattr(res_ref, "diameter", None)
                else res_ref.length * res_ref.width)

    # ---- Conditions ---------------------------------------------------------
    # kind decides what goes in the arm and whether a complex is made at all.
    conditions = [{"name": "siRNA-%02d" % (i + 1), "kind": "sirna",
                   "source": SIRNA_POSITIONS[i]} for i in range(p.n_sirna)]
    for use, name, kind, src in [
            (p.use_scrambled, "scrambled", "sirna", TUBE_SCRAMBLED),
            (p.use_vehicle, "water vehicle", "vehicle", TUBE_WATER),
            (p.use_reagent_only, "reagent-only", "reagent_only", None),
            (p.use_untreated, "untransfected", "untreated", None)]:
        if use:
            conditions.append({"name": name, "kind": kind, "source": src})

    n_cond = len(conditions)
    n_blocks = int(math.ceil(n_cond / float(ROWS_PER_BLOCK)))
    dosed = [c for c in conditions if c["kind"] != "untreated"]
    sourced = [c for c in conditions if c["source"] is not None]
    n_wells, n_dosed_wells = n_cond * reps, len(dosed) * reps
    last_column = FIRST_COLUMN - 1 + n_blocks * reps

    # Layout feasibility first: everything below indexes the plate, so a map
    # that does not fit has to fail here with a sentence rather than lower
    # down with an IndexError.
    if last_column > len(cells.columns()):
        raise RuntimeError(
            "%d conditions at %d replicate(s) need columns %d to %d, the plate "
            "has %d. Lower replicates, lower n_sirna, or drop a control.%s"
            % (n_cond, reps, FIRST_COLUMN, last_column, len(cells.columns()),
               " Setting FIRST_COLUMN to 1 buys %d column(s), at the cost of "
               "the evaporation buffer." % (FIRST_COLUMN - 1)
               if FIRST_COLUMN > 1 else ""))
    if PREP_FIRST_COLUMN - 1 + n_blocks > len(prep.columns()):
        raise RuntimeError("%d condition blocks run past column %d of the prep "
                           "plate." % (n_blocks, len(prep.columns())))

    # Each condition carries its own layout: which prep well holds it and which
    # destination wells it fills. Randomising the slot order decouples complex
    # age from condition number.
    order = list(range(n_cond))
    if RANDOMISE_PLATE:
        random.Random(RANDOM_SEED).shuffle(order)
    for slot, c_i in enumerate(order):
        c = conditions[c_i]
        block, row = divmod(slot, ROWS_PER_BLOCK)
        first = FIRST_COLUMN - 1 + block * reps
        c["number"] = c_i + 1
        c["dests"] = [cells.rows()[row][first + k] for k in range(reps)]
        # An untransfected condition never holds a complex, so it gets no prep
        # well. Reserving one it never uses is how a bench sheet starts lying.
        c["prep"] = (None if c["kind"] == "untreated"
                     else prep.rows()[row][PREP_FIRST_COLUMN - 1 + block])
    exchange_wells = [w for c in conditions for w in c["dests"]]

    # ---- Volumes, all derived -----------------------------------------------
    # Equal arms, as the client's own chain has them: each is half the dose.
    arm_per_well = p.dose_ul / 2.0
    complex_ul = round(p.dose_ul * reps * EXCESS + PREP_DEAD, 1)
    arm_ul = round(complex_ul / 2.0, 1)
    sirna_draw = round(arm_ul * (p.sirna_ul / arm_per_well), 2)
    optimem_in_arm = round(arm_ul - sirna_draw, 2)

    mix_total = round(arm_ul * len(dosed) * EXCESS + TUBE_DEAD, 1)
    reagent_neat = round(mix_total * (p.reagent_ul / arm_per_well), 2)
    optimem_in_mix = round(mix_total - reagent_neat, 2)

    # Master mix tubes, claimed from the END of the siRNA pool so the low
    # positions keep their numbering.
    tubes_wanted = max(1, int(math.ceil(mix_total / MIX_SPLIT_THRESHOLD)))
    spare = SIRNA_POSITIONS[p.n_sirna:]
    mix_tubes = [TUBE_MIX] + list(spare[-(tubes_wanted - 1):]
                                  if tubes_wanted > 1 else [])
    per_mix_tube = round(mix_total / len(mix_tubes), 1)

    # The residue is NOT a free parameter: it is whatever REMOVE_Z leaves over
    # this well's floor. You say what you want left on the cells; the top-up
    # follows. The true figure is this or a little more - a meniscus and an
    # off-centre tip both work against you - so treat it as a floor.
    residual_ul = round(REMOVE_Z * cells_area, 1)
    remove_ul = round(max(0.0, p.arrival_ul - residual_ul), 1)
    topup_ul = round(p.well_target_ul - residual_ul, 1)

    optimem_total = round(optimem_in_arm * len(sourced)
                          + arm_ul * sum(1 for c in conditions
                                         if c["kind"] == "reagent_only")
                          + optimem_in_mix, 1)
    growth_total = round(max(0.0, topup_ul) * n_wells * EXCESS, 1)
    waste_total = round(remove_ul * n_wells, 1)

    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(reagent_neat + TUBE_DEAD, TUBE_LOAD_STEP)

    # ---- Reservoir plan -----------------------------------------------------
    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        n = min(max(1, int(math.ceil(total / per_channel))), max(1, len(available)))
        return n, min(RESERVOIR_FILL_MAX, roundup(total / n + res_dead, 500))

    n_growth_ch, growth_load = channel_plan(growth_total, GROWTH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_total, OPTIMEM_CHANNELS)
    growth_used = GROWTH_CHANNELS[:n_growth_ch]
    optimem_used = OPTIMEM_CHANNELS[:n_optimem_ch]

    # ---- Belief about what is in every vessel -------------------------------
    # Keyed by the Well object, never by its name. Five labware on this deck
    # have a well called A1 - the Lipofectamine tube, a growth-medium channel,
    # a prep well, a destination well - and a dict keyed by name silently
    # merges them into one number. The config above names positions because a
    # human reads it; everything past here works on wells.
    mix_wells = [tubes[t] for t in mix_tubes]
    growth_wells = [reservoir[ch] for ch in growth_used]
    optimem_wells = [reservoir[ch] for ch in optimem_used]
    for c in sourced:
        c["src"] = tubes[c["source"]]

    level = {tubes[TUBE_LIPO]: lipo_load, tubes[TUBE_WATER]: sirna_load}
    level.update({w: 0.0 for w in mix_wells})
    level.update({c["src"]: sirna_load for c in sourced if c["kind"] == "sirna"})
    level.update({w: growth_load for w in growth_wells})
    level.update({w: optimem_load for w in optimem_wells})
    level.update({c["prep"]: 0.0 for c in dosed})

    # ---- Timing and tips ----------------------------------------------------
    exchange_min = n_wells * SECONDS_PER_EXCHANGE_WELL / 60.0
    delivery_min = n_dosed_wells * SECONDS_PER_DELIVERY / 60.0
    n_exchange_cols = n_blocks * reps

    # One tip serves every bulk transfer: it dispenses from above the rim and
    # touches nothing. Everything that enters a well gets its own.
    tips300 = 1 + len(mix_tubes) + len(dosed) + n_exchange_cols + 1
    tips20 = len(sourced) + 1 + len(dosed)

    def split_equal(volume, cap):
        """Equal loads, not a full load and a crumb, so the whole transfer is
        metered by one part of the pipette's range."""
        if volume <= 0:
            return []
        n = max(1, int(math.ceil(volume / cap)))
        return [volume / n] * n

    def predict_strokes(volume, pre_complex, cap):
        stroke = min(volume * 0.5, cap * 0.8)
        if stroke < 1.0:
            return 0, 0.0
        passes, lim = ((MIX_PASSES_MIX, MIX_REPS_MAX_MIX) if pre_complex
                       else (MIX_PASSES_CPLX, MIX_REPS_MAX_CPLX))
        return min(lim, max(MIX_REPS_MIN,
                            int(math.ceil(passes * volume / stroke)))), stroke

    # ---- Preflight. Fail now, not halfway through a plate of cells. ---------
    problems = []

    def check(ok, msg):
        if not ok:
            problems.append(msg)

    assigned = ([TUBE_LIPO, TUBE_WATER, TUBE_SCRAMBLED] + mix_tubes
                + [c["source"] for c in conditions if c["kind"] == "sirna"
                   and c["source"] != TUBE_SCRAMBLED])
    clash = sorted({x for x in assigned if assigned.count(x) > 1})
    check(not clash,
          "A tube position is assigned to more than one thing: %s. The master "
          "mix may have claimed a position a siRNA is using; lower n_sirna or "
          "raise MIX_SPLIT_THRESHOLD." % ", ".join(clash))
    res_clash = sorted(set(GROWTH_CHANNELS) & set(OPTIMEM_CHANNELS))
    check(not res_clash,
          "A reservoir channel is assigned to both liquids: %s. Growth medium "
          "and Opti-MEM must never share a channel." % ", ".join(res_clash))

    # The one that stops most runs. Fewer replicates make it WORSE, so the
    # remedy has to be the stock, not the plate.
    want = p.sirna_ul * 5.0 / max(sirna_draw, 0.01)
    check(sirna_draw >= P20_MIN,
          "The siRNA draw is %.2f uL per condition, under the P20's %.1f uL "
          "floor. This is NOT fixed by changing replicates - fewer replicates "
          "make it smaller. The working stock must arrive dilute enough that "
          "about %.2f uL per well is the right dose, roughly %.0fx weaker than "
          "one giving %.2f uL. Ask the client before running."
          % (sirna_draw, P20_MIN, want, want / max(p.sirna_ul, 0.01), p.sirna_ul))
    check(reagent_neat >= P20_MIN,
          "The neat Lipofectamine draw is %.2f uL, under the P20's %.1f uL "
          "floor. Run more conditions or replicates." % (reagent_neat, P20_MIN))

    # Everything the P300 is asked to meter. At one or two replicates the arm
    # volumes fall under its floor and the transfer would be guesswork.
    p300_jobs = [("an arm of Opti-MEM", optimem_in_arm),
                 ("a master mix share", arm_ul),
                 ("the medium top-up", topup_ul)]
    smallest = min(v for _, v in p300_jobs)
    which = [n for n, v in p300_jobs if v == smallest][0]
    check(smallest >= P300_MIN,
          "The P300 would be asked to meter %.1f uL (%s), under its %.0f uL "
          "floor. Raise replicates, raise the dose, or raise the medium left "
          "on the cells, depending on which of those it is."
          % (smallest, which, P300_MIN))

    n_loads = max(1, int(math.ceil(p.dose_ul / P20_DELIVERY_CAP)))
    check(n_loads == 1,
          "A %.1f uL dose is %d P20 aspirations, so it arrives as %d drops of "
          "%.1f uL. Below about 10 uL a drop does not detach - it stays on the "
          "tip. Hold the dose at %.0f uL or less."
          % (p.dose_ul, n_loads, n_loads, p.dose_ul / n_loads, P20_DELIVERY_CAP))
    check(p.dose_ul >= P20_MIN,
          "A %.1f uL dose is under the P20's %.1f uL floor." % (p.dose_ul, P20_MIN))
    check(p.sirna_ul < arm_per_well and p.reagent_ul < arm_per_well,
          "siRNA (%.2f uL) or Lipofectamine (%.2f uL) does not fit an arm of "
          "%.2f uL." % (p.sirna_ul, p.reagent_ul, arm_per_well))

    check(complex_ul <= prep_max,
          "A finished complex is %.1f uL, over the %.0f uL prep well. Lower "
          "replicates or the dose." % (complex_ul, prep_max))
    check(per_mix_tube <= TUBE_MAX,
          "The master mix is %.0f uL and wants %d tube(s), but only %d are "
          "free, so each would hold %.0f uL against a %.0f uL tube. Lower "
          "n_sirna to free a position, or run fewer replicates."
          % (mix_total, tubes_wanted, len(mix_tubes), per_mix_tube, TUBE_MAX))
    check(complex_ul / prep_area > SUBMERGE,
          "A finished complex stands only %.2f mm deep in a prep well, too "
          "shallow to aim a tip %.1f mm under. Use a narrower prep plate."
          % (complex_ul / prep_area, SUBMERGE))

    check(residual_ul < p.arrival_ul,
          "REMOVE_Z of %.2f mm leaves %.0f uL behind, but the cells only "
          "arrive in %.0f. Lower REMOVE_Z." % (REMOVE_Z, residual_ul, p.arrival_ul))
    check(topup_ul >= P300_MIN,
          "You want %.0f uL left on the cells, but REMOVE_Z of %.2f mm already "
          "leaves %.0f uL, so the top-up is only %.1f uL - under the P300's "
          "%.0f uL floor. Lower REMOVE_Z, or ask for more medium on the cells."
          % (p.well_target_ul, REMOVE_Z, residual_ul, topup_ul, P300_MIN))
    check(remove_ul >= P300_MIN,
          "Only %.1f uL would be removed per well, under the P300's %.0f uL "
          "floor. Either the cells arrive in less than you think, or REMOVE_Z "
          "is too high to be worth doing." % (remove_ul, P300_MIN))
    check(0.0 < REMOVE_Z <= cells_depth - 1.0,
          "REMOVE_Z is %.2f mm; the well is %.2f mm deep." % (REMOVE_Z, cells_depth))
    check(p.well_target_ul + p.dose_ul <= cells_max,
          "%.0f uL after the change plus a %.0f uL dose is over the %.0f uL "
          "well." % (p.well_target_ul, p.dose_ul, cells_max))
    check(waste_total <= WASTE_MAX,
          "The run sends %.1f mL to waste, over the %.0f mL trough."
          % (waste_total / 1000.0, WASTE_MAX / 1000.0))

    check(per_channel > 0,
          "A channel of %s holds %.1f mL to the working fill but needs %.2f mL "
          "just to reach %.1f mm of depth: too shallow to aim into."
          % (RESERVOIR, RESERVOIR_FILL_MAX / 1000.0, res_dead / 1000.0,
             RESERVOIR_MIN_DEPTH))
    check(n_growth_ch <= len(GROWTH_CHANNELS),
          "Growth medium needs %d channel(s) at %.2f mL usable each, %d "
          "assigned." % (n_growth_ch, per_channel / 1000.0, len(GROWTH_CHANNELS)))
    check(n_optimem_ch <= len(OPTIMEM_CHANNELS),
          "Opti-MEM needs %d channel(s), %d assigned."
          % (n_optimem_ch, len(OPTIMEM_CHANNELS)))
    check(growth_load - res_dead >= topup_ul,
          "One top-up takes %.1f uL but only %.0f uL sits above the %.0f uL "
          "floor of a growth-medium channel."
          % (topup_ul, growth_load - res_dead, res_dead))
    check(growth_load / res_area <= res_ref.depth - 1.0,
          "%.2f mL stands %.1f mm deep in a channel only %.1f mm tall."
          % (growth_load / 1000.0, growth_load / res_area, res_ref.depth))

    check(tips300 <= 96 * len(racks300),
          "Need %d P300 tips, %d rack(s) loaded. Add a slot to SLOTS_300_EXTRA."
          % (tips300, len(racks300)))
    check(tips20 <= 96 * len(racks20),
          "Need %d P20 tips, %d rack(s) loaded. Add a slot to SLOTS_20_EXTRA."
          % (tips20, len(racks20)))
    check(MEDIUM_CHANGE_FIRST or exchange_min <= p.incubation_min,
          "The medium change needs about %.0f min but the incubation is only "
          "%d. Raise the incubation, lower the well count, or set "
          "MEDIUM_CHANGE_FIRST = True." % (exchange_min, p.incubation_min))

    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- What to load -------------------------------------------------------
    say("=" * 74)
    say("siRNA TRANSFECTION  |  %d conditions x %d replicate(s) = %d wells, "
        "%.1f uL each" % (n_cond, reps, n_wells, p.dose_ul))
    say("PIPETTES: %s on %s, %s on %s" % (P300, P300_MOUNT, P20, P20_MOUNT))
    say("DECK: cells S%d, prep S%d, waste S%d, reservoir S%d, tubes S%d, "
        "tips S%d (20) and S%d (300)"
        % (SLOT_CELLS, SLOT_PREP, SLOT_WASTE, SLOT_RESERVOIR, SLOT_TUBES,
           SLOT_TIPS_20, SLOT_TIPS_300))
    say("-" * 74)
    # Every position carries its slot. Five labware on this deck have a well
    # called A1, and a bare "A1" in a load list is how a reagent ends up in the
    # wrong vessel.
    say("LOAD, 1.5 mL rack in slot %d:" % SLOT_TUBES)
    say("  S%d:%-3s neat Lipofectamine, %.0f uL  (uses %.2f)"
        % (SLOT_TUBES, TUBE_LIPO, lipo_load, reagent_neat))
    for c in sourced:
        if c["source"] != TUBE_LIPO:
            say("  S%d:%-3s %s, %.0f uL  (uses %.2f)"
                % (SLOT_TUBES, c["source"], c["name"], sirna_load, sirna_draw))
    say("  LEAVE EMPTY (robot fills): %s"
        % ", ".join("S%d:%s" % (SLOT_TUBES, t) for t in mix_tubes))
    free = [t for t in spare if t not in mix_tubes]
    if free:
        say("  LEAVE EMPTY (unused): %s"
            % ", ".join("S%d:%s" % (SLOT_TUBES, t) for t in free))
    say("-" * 74)
    say("LOAD, %s in slot %d:" % (RESERVOIR, SLOT_RESERVOIR))
    for label_, used, load, total in [("GROWTH MEDIUM", growth_used, growth_load,
                                       growth_total),
                                      ("OPTI-MEM", optimem_used, optimem_load,
                                       optimem_total)]:
        left = total
        for ch in used:
            takes = min(left, load - res_dead)
            say("  S%d:%-4s %s, %.0f uL  (run draws %.0f; %.0f unreachable)"
                % (SLOT_RESERVOIR, ch, label_, load, takes, res_dead))
            left -= takes
    unused_ch = ([c for c in GROWTH_CHANNELS if c not in growth_used]
                 + [c for c in OPTIMEM_CHANNELS if c not in optimem_used])
    if unused_ch:
        say("  LEAVE EMPTY: %s"
            % ", ".join("S%d:%s" % (SLOT_RESERVOIR, c) for c in unused_ch))
    say("-" * 74)
    say("WASTE, %s in slot %d: EMPTY. The run sends %.2f mL to it."
        % (WASTE_LABWARE, SLOT_WASTE, waste_total / 1000.0))
    say("PREP PLATE, %s in slot %d: EMPTY. The robot fills %d well(s), %.1f uL "
        "each." % (PREP_PLATE, SLOT_PREP, len(dosed), complex_ul))
    say("CELLS, %s in slot %d: already plated in %.0f uL. The robot exchanges "
        "it." % (CELLS_PLATE, SLOT_CELLS, p.arrival_ul))
    say("-" * 74)

    # ---- Plate map, as a grid you can hold against the plate ----------------
    say("PLATE MAP, slot %d  (number = condition, . = unused)" % SLOT_CELLS)
    grid = {w.well_name: c["number"] for c in conditions for w in c["dests"]}
    say("     " + " ".join("%3d" % i for i in range(1, len(cells.columns()) + 1)))
    for r_i, row in enumerate(cells.rows()):
        say(("  %s  " % "ABCDEFGH"[r_i]
             + " ".join("%3s" % grid.get(w.well_name, ".") for w in row)).rstrip())
    say("-" * 74)
    say("CONDITIONS  (prep well -> destination wells)")
    for c in sorted(conditions, key=lambda c: c["number"]):
        say("  %2d %-15s %-14s %-12s -> %s"
            % (c["number"], c["name"], "(%s)" % c["kind"],
               "no prep well" if c["prep"] is None
               else "S%d:%s" % (SLOT_PREP, c["prep"].well_name),
               ", ".join(w.well_name for w in c["dests"])))
    say("-" * 74)
    say("Per condition: arm %.1f uL each, complex %.1f uL (%.2f siRNA + %.2f "
        "Opti-MEM + %.1f master mix)"
        % (arm_ul, complex_ul, sirna_draw, optimem_in_arm, arm_ul))
    say("Master mix %.1f uL = %.2f neat Lipofectamine + %.1f Opti-MEM, shared "
        "by %d condition(s)" % (mix_total, reagent_neat, optimem_in_mix, len(dosed)))
    say("Bulk: %.2f mL growth medium, %.2f mL Opti-MEM, %.2f mL to waste"
        % (growth_total / 1000.0, optimem_total / 1000.0, waste_total / 1000.0))
    say("Tips: %d P20, %d P300" % (tips20, tips300))

    # ---- Notes, not reasons to stop -----------------------------------------
    notes = [
        "siRNA draw is %.2f uL per condition from a %.0f uL load. Below about "
        "2 uL the P20 is at its least accurate and the error lands on a whole "
        "condition at once."
        % (sirna_draw, sirna_load),

        "Medium change: REMOVE_Z of %.2f mm over a %.1f mm2 floor leaves about "
        "%.0f uL, so the robot pulls %.0f uL to waste and puts %.1f uL back to "
        "reach the %.0f uL you asked for. That residue is geometry, not a "
        "setting - a meniscus and an off-centre tip both push it up, so treat "
        "%.0f uL as a floor and the real total as %.0f uL or a little more."
        % (REMOVE_Z, cells_area, residual_ul, remove_ul, topup_ul,
           p.well_target_ul, residual_ul, p.well_target_ul),

        "Dose is %.1f uL as ONE aspiration and ONE release, %.2f mm %s the rim. "
        "The tip never enters the well, so one tip per condition carries "
        "nothing between replicates and the release height does not depend on "
        "knowing the well volume exactly."
        % (p.dose_ul, abs(DELIVER_Z_FROM_TOP),
           "above" if DELIVER_Z_FROM_TOP >= 0 else "below"),

        "Complexes are drawn from the FLOOR of the prep well, so anything that "
        "settles over %d min comes with them. The tip is touched off against "
        "the dry upper wall on the way out to shed what that costs."
        % p.incubation_min,

        "Reservoir: growth medium in %s, Opti-MEM in %s, opposite ends of the "
        "trough. %.2f mL per channel is unreachable, because the floor is wide "
        "and the tip cannot aim under a surface thinner than %.1f mm."
        % (", ".join(growth_used), ", ".join(optimem_used), res_dead / 1000.0,
           RESERVOIR_MIN_DEPTH),
    ]
    if MEDIUM_CHANGE_FIRST:
        notes.append(
            "MEDIUM_CHANGE_FIRST is True, so the cells are off the incubator "
            "for about %.0f min. Leaving it False runs the exchange inside the "
            "incubation and brings that down to %.0f."
            % (exchange_min + p.stand_min + p.incubation_min + delivery_min,
               exchange_min + delivery_min))
    else:
        notes.append(
            "The exchange (%.0f min) runs inside the %d min incubation, so the "
            "cells are off the incubator for about %.0f min rather than %.0f. "
            "The remaining %.0f min is waited out afterwards."
            % (exchange_min, p.incubation_min, exchange_min + delivery_min,
               exchange_min + p.stand_min + p.incubation_min + delivery_min,
               max(0.0, p.incubation_min - exchange_min)))
    notes.append(
        "Delivery is %d well(s) on one channel, about %.0f min, so complex age "
        "runs from %d to about %.0f min across the plate. %s"
        % (n_dosed_wells, delivery_min, p.incubation_min,
           p.incubation_min + delivery_min,
           "The map is RANDOMISED (seed %d), so that age is noise rather than a "
           "trend across condition number." % RANDOM_SEED if RANDOMISE_PLATE
           else "RANDOMISE_PLATE is False, so complex age tracks condition "
                "number exactly and any trend across conditions is unreadable."))
    if delivery_min > AGE_SPREAD_WARN_MIN:
        notes.append(
            "That %.0f min spread is over the %.0f min we flagged as worth "
            "worrying about. Fewer wells is the only real fix on two mounts."
            % (delivery_min, AGE_SPREAD_WARN_MIN))
    if len(mix_tubes) > 1:
        notes.append(
            "The master mix is %.0f uL, over the %.0f uL one-tube threshold, so "
            "it is split across %s. Those came from the siRNA pool."
            % (mix_total, MIX_SPLIT_THRESHOLD, ", ".join(mix_tubes)))
    spare_cols = ([str(i) for i in range(1, FIRST_COLUMN)]
                  + [str(i) for i in range(last_column + 1,
                                           len(cells.columns()) + 1)])
    if spare_cols:
        notes.append(
            "Columns %s are unused. Filling them with medium gives an "
            "evaporation buffer, which over 24-96 h is a real effect."
            % ", ".join(spare_cols))
    for n in notes:
        say("NOTE: %s" % n)
    if DRY_RUN:
        say("DRY RUN: tips returned, delays skipped")
    say("=" * 74)

    # ---- Helpers ------------------------------------------------------------
    def done(pip):
        pip.return_tip() if DRY_RUN else pip.drop_tip()

    def pause(seconds):
        if not DRY_RUN:
            protocol.delay(seconds=seconds)

    def wait(minutes, why):
        if minutes <= 0:
            return
        if DRY_RUN:
            say("DRY RUN: skipping %.0f min (%s)" % (minutes, why))
        else:
            say("Waiting %.0f min: %s" % (minutes, why))
            protocol.delay(minutes=minutes)

    def cone_z(ul):
        """1.5 mL Safe-Lock. SOURCE TUBES ONLY - a plate well is not a cone:
        a cone puts the first 320 uL in 17 mm, a flat 96-well in about 8."""
        if ul <= 0:
            return MIN_Z
        surface = (EP_CONE_MM * (ul / EP_CONE_UL) ** (1.0 / 3.0) if ul <= EP_CONE_UL
                   else EP_CONE_MM + (ul - EP_CONE_UL) / EP_BARREL_UL_PER_MM)
        return max(MIN_Z, surface - SUBMERGE)

    def flat_z(ul, area):
        """Anything with a flat or shallow-V floor - a plate well or a trough
        channel. Surface is volume over area; the tip aims SUBMERGE under it."""
        return MIN_Z if ul <= 0 else max(MIN_Z, ul / area - SUBMERGE)

    def prep_z(ul):
        return flat_z(ul, prep_area)

    def res_z(ul):
        return flat_z(ul, res_area)

    def floor_z(_ul):
        """For anything holding a complex: aim at the floor regardless of what
        is believed to be above it."""
        return MIN_Z

    def where(w):
        return "%s in slot %s" % (w.well_name, w.parent.parent)

    def take(pip, w, volume, z, rate=ASPIRATE_RATE, touch=True):
        """One aspiration out of one tracked well, aimed where `z` says and
        touched off on the way out so the film on the outside of the tip does
        not ride into the destination. Every draw in this protocol goes through
        here, which is why the levels can be trusted."""
        after = level[w] - volume
        if after < -0.05:
            raise RuntimeError("%s: asked for %.2f uL, %.2f believed left."
                               % (where(w), volume, level[w]))
        pip.aspirate(volume, w.bottom(z(after)), rate=rate)
        if touch:
            pause(1)
            pip.touch_tip(w, v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        level[w] = after

    def give(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Laid in under the surface the liquid will have afterwards. Dropped
        through air a surfactant foams, and foam interferes with complexes."""
        after = level[w] + volume
        pip.dispense(volume, w.bottom(z(after)), rate=rate, push_out=0)
        level[w] = after

    def bulk(pip, dest, volume, pool):
        """Buffer from a reservoir pool into a well, released from below the
        rim so the tip never touches what is already there. That is what lets
        one tip serve any number of wells."""
        for this in split_equal(volume, P300_CAP):
            src = next((w for w in pool if level[w] - res_dead >= this - 0.05),
                       None)
            if src is None:
                raise RuntimeError(
                    "No channel of %s can give %.1f uL above its %.2f mL floor. "
                    "Pour more, or assign another channel."
                    % (", ".join(w.well_name for w in pool), this,
                       res_dead / 1000.0))
            take(pip, src, this, res_z, rate=BULK_RATE, touch=False)
            pip.dispense(this, dest.top(DISPENSE_FROM_TOP), rate=BULK_RATE)
            pip.blow_out(dest.top(DISPENSE_FROM_TOP))
            if dest in level:
                level[dest] += this

    def take_mix(pip, volume):
        """Out of whichever master mix tube still holds enough. Raises rather
        than quietly aspirating air when none does."""
        src = next((w for w in mix_wells if level[w] >= volume - 0.05), None)
        if src is None:
            raise RuntimeError(
                "No master mix tube holds %.1f uL (%s). The mix ran short, so "
                "EXCESS is too thin for this many conditions."
                % (volume, ", ".join("%s=%.1f" % (w.well_name, level[w])
                                     for w in mix_wells)))
        take(pip, src, volume, cone_z)

    def mix_well(pip, w, z, pre_complex):
        reps_, stroke = predict_strokes(level[w], pre_complex,
                                        pip.max_volume - 0.5)
        for _ in range(reps_):
            pip.aspirate(stroke, w.bottom(MIN_Z), rate=GENTLE_RATE)
            pip.dispense(stroke, w.bottom(z(level[w])), rate=GENTLE_RATE,
                         push_out=0)

    def change_medium():
        """Spent medium out to waste, fresh medium in. The removal tip only
        ever sees destination wells and the waste trough; the fresh tip only
        ever sees the reservoir and the air above a well. They are never the
        same tip, and the removal tip is binned before the clean one is picked
        up, so nothing carries spent medium back into the reservoir."""
        say("   removing %.0f uL from %d well(s) to waste, one tip per column"
            % (remove_ul, n_wells))
        wanted = {w.well_name for w in exchange_wells}
        for col in range(FIRST_COLUMN - 1, last_column):
            p300.pick_up_tip()
            for w in cells.columns()[col]:
                if w.well_name not in wanted:
                    continue
                for this in split_equal(remove_ul, P300_CAP):
                    p300.aspirate(this, w.bottom(REMOVE_Z), rate=ASPIRATE_RATE)
                    p300.dispense(this, waste["A1"].top(-5.0), rate=BULK_RATE)
                    p300.blow_out(waste["A1"].top(-5.0))
            done(p300)
        say("   topping up %.1f uL into %d well(s), one clean tip"
            % (topup_ul, n_wells))
        p300.pick_up_tip()
        for w in exchange_wells:
            bulk(p300, w, topup_ul, growth_wells)
        done(p300)

    # =========================================================================
    # 0. Medium change, if the client's original order was asked for.
    # =========================================================================
    if MEDIUM_CHANGE_FIRST:
        say(">> 0. Medium change, before preparation")
        change_medium()

    # =========================================================================
    # 1. Opti-MEM into every prep well and into the master mix tube(s).
    #    One tip for the lot: it dispenses from above and touches nothing.
    # =========================================================================
    say(">> 1. Opti-MEM into %d prep well(s) and %d master mix tube(s)"
        % (len(dosed), len(mix_tubes)))
    p300.pick_up_tip()
    for c in dosed:
        # A reagent-only control gets Opti-MEM in place of its siRNA, so the
        # arm volume and the lipid dose match every other condition exactly.
        volume = arm_ul if c["kind"] == "reagent_only" else optimem_in_arm
        bulk(p300, c["prep"], volume, optimem_wells)
    for w in mix_wells:
        bulk(p300, w, optimem_in_mix / len(mix_wells), optimem_wells)
    done(p300)

    # =========================================================================
    # 2. siRNA, scrambled and water into their arms. Fresh tip every time.
    #    Fewer tips would score better, but a trace of the wrong siRNA makes
    #    that condition's knockdown data meaningless. This is where to spend.
    # =========================================================================
    say(">> 2. siRNA and vehicle into the arms, %.2f uL each, fresh tip"
        % sirna_draw)
    for c in sourced:
        w = c["prep"]
        p20.pick_up_tip()
        take(p20, c["src"], sirna_draw, cone_z)
        give(p20, w, sirna_draw, prep_z)
        if p.mix_sirna:
            p20.mix(2, min(P20_CAP, level[w] * 0.4), w.bottom(MIN_Z),
                    rate=ASPIRATE_RATE)
        p20.blow_out(w.top(DISPENSE_FROM_TOP))
        done(p20)

    # =========================================================================
    # 3. One lipid master mix for the whole run, then let it stand. Pooled
    #    rather than made per condition because drawing neat lipid is the least
    #    accurate operation here: once per run, not once per well.
    # =========================================================================
    say(">> 3. Master mix: %.2f uL neat Lipofectamine into %.1f uL Opti-MEM"
        % (reagent_neat, optimem_in_mix))
    lipo = tubes[TUBE_LIPO]
    p20.pick_up_tip()
    for w in mix_wells:
        for this in split_equal(reagent_neat / len(mix_wells), P20_CAP):
            # Pre-wet, so the film on the tip wall is already there when the
            # real volume is measured. Net zero, so the level is untouched.
            z = cone_z(level[lipo] - this)
            p20.aspirate(this, lipo.bottom(z), rate=ASPIRATE_RATE)
            p20.dispense(this, lipo.bottom(z + 1.0), rate=ASPIRATE_RATE)
            take(p20, lipo, this, cone_z)
            give(p20, w, this, cone_z)
    done(p20)
    for w in mix_wells:
        p300.pick_up_tip()
        mix_well(p300, w, cone_z, pre_complex=True)
        done(p300)
    wait(p.stand_min, "diluted Lipofectamine standing")

    # =========================================================================
    # 4. Combine. Every condition in one pass, then a single incubation, so all
    #    of them wait the same time. One tip per condition: the mix is shared,
    #    so a tip that has entered a condition's well must never go back in.
    # =========================================================================
    say(">> 4. Combining, %.1f uL of master mix into each of %d condition(s)"
        % (arm_ul, len(dosed)))
    for c in dosed:
        p300.pick_up_tip()
        for this in split_equal(arm_ul, P300_CAP):
            take_mix(p300, this)
            give(p300, c["prep"], this, prep_z)
        mix_well(p300, c["prep"], prep_z, pre_complex=False)
        done(p300)

    # =========================================================================
    # 5. The incubation, with the medium change inside it by default. The
    #    complexes form in the prep plate either way.
    # =========================================================================
    if MEDIUM_CHANGE_FIRST:
        wait(p.incubation_min, "complex formation, identical for all conditions")
    else:
        say(">> 5. Incubation %d min, with the medium change inside it"
            % p.incubation_min)
        change_medium()
        wait(max(0.0, p.incubation_min - exchange_min),
             "remainder of the complex incubation")

    # =========================================================================
    # 6. Onto the cells. One aspiration from the floor of the prep well, one
    #    release above the rim, a blowout to help the drop let go.
    # =========================================================================
    say(">> 6. Delivering %.1f uL to %d well(s), one drop each, %.2f mm %s the "
        "rim" % (p.dose_ul, n_dosed_wells, abs(DELIVER_Z_FROM_TOP),
                 "above" if DELIVER_Z_FROM_TOP >= 0 else "below"))
    made = 0
    for c in dosed:
        p20.pick_up_tip()
        for w in c["dests"]:
            take(p20, c["prep"], p.dose_ul, floor_z)
            p20.dispense(p.dose_ul, w.top(DELIVER_Z_FROM_TOP), rate=DISPENSE_RATE)
            p20.blow_out(w.top(DELIVER_Z_FROM_TOP))
            made += 1
        done(p20)

    # =========================================================================
    # 7. Counts, asserted rather than hoped for.
    # =========================================================================
    if made != n_dosed_wells:
        raise RuntimeError("Delivered %d wells, planned %d." % (made, n_dosed_wells))
    say("-" * 74)
    say("DONE: %d well(s) exchanged, %d dosed with %.1f uL, %d untransfected "
        "on fresh medium only." % (n_wells, made, p.dose_ul, n_wells - made))
    say("Plate map seed: %s"
        % (RANDOM_SEED if RANDOMISE_PLATE else "not randomised"))
    say("=" * 74)




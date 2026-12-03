"""
siRNA transfection - OT-2, 96-well (P300 single left, P20 single right)
Team X, MRes SSB Opentrons Hackathon 2026. Client: Maria Weinert, Skene lab.

WHAT THE ROBOT DOES
  0. Medium change - only here if MEDIUM_CHANGE_FIRST is True.
  1. P300: Opti-MEM into each prep well and into the master-mix tube(s).
  2. P20:  siRNA / scrambled / water into each prep well. Fresh tip each.
  3. P20:  neat Lipofectamine into the master mix. P300 mixes it. Stand.
  4. P300: master mix into each prep well and mix. These are the complexes.
  5. Incubate. By default the medium change happens during this wait.
  6. P20:  one drop (<= 20 uL) of complex per well, released above the rim,
           so the tip never touches the cells. One tip per condition.

Medium change: COLUMN BY COLUMN - drain a column to waste, refill it, move on.
Draining the whole plate first leaves the earliest wells sitting at ~1 mm of
medium for as long as the whole drain takes (14 min at 72 wells) on an open
deck. Interleaving caps that at one column. Two tips per column, because a tip
that has touched spent medium must never go near the clean reservoir.

Tube aiming: by default every draw from a source tube is taken 1 mm off the
floor rather than from a computed liquid surface. That works with any tube
geometry - Eppendorf, Starlab, NEST screwcap on an aluminium block - which the
surface model does not. Every draw touches off afterwards to shed the film.

NOT AUTOMATED: cell plating, the 24-96 h incubation, the 16 h medium change.
"""

import math
from opentrons import protocol_api

metadata = {
    "apiLevel": "2.19",
    "protocolName": "siRNA transfection, 96-well high throughput (P300 + P20)",
    "author": "Team X, MRes SSB 2026",
}

REMOVE_Z = 1.0             # mm above the cell-well floor when removing medium.
                           # This single number also fixes how much is left
                           # behind: REMOVE_Z x the well's floor area. The
                           # protocol computes that and prints it.

DELIVER_Z_FROM_TOP = 2.0   # mm above the cell-well rim where the drop is released

# ---- Travel height ----------------------------------------------------------
# The OT-2 plans a hop from the height of where the tip IS to the height of
# where it is GOING. It does not look at what sits in between. With a
# Temperature Module on the deck that is a crash waiting to happen: the module
# raises its labware to 80.09 mm and the aluminium block is another 49.35 mm,
# so the block tops out at 129.44 mm while every other labware here is under
# 32 mm. Any hop planned between two short labware flies ~90 mm BELOW the top
# of the block. So every move that crosses from one labware to another is
# forced up to SAFE_Z first.
#
# The ceiling on this deck is 147 mm - above that the API refuses with
# "Arc out of bounds in the Z-axis", which is a loud failure in simulation,
# not a silent one on the robot. 140 clears the block by 10.6 mm, the same
# margin Opentrons uses over ordinary labware, and leaves 7 mm under the
# ceiling. Re-check this if you add a taller pipette or taller labware.
SAFE_Z = 140.0
TUBE_SLOT = 7              # move the rack here if you move the module
MEDIUM_CHANGE_FIRST = True
SECONDS_PER_EXCHANGE_WELL = 12.0   # estimate; sets the wait after the exchange

# ---- Temperature module (optional) ------------------------------------------
# The tube rack can sit on a Temperature Module. NOT a thermocycler - a
# thermocycler takes a 96-well PCR plate only and occupies four slots.
#
# One block, one temperature: turning this on also chills the neat
# Lipofectamine (more viscous, harder to pipette accurately) and the master mix
# during its stand. Only turn it on if that is what you want.
# Whether the module is on the deck is a RUNTIME parameter, not a constant.
# A constant can disagree with the deck, and when it does the robot believes
# slot 7 tops out at 79.85 mm when it really tops out at 129.44 mm, and it
# drives the tip through the side of the block. Asking at run time means the
# answer always matches what is actually sitting there.
# 10 C, not 4. The module's range is 4-95 C, so 4 is allowed, but at 4 C on an
# open deck the block and the outside of the tubes collect condensation over a
# 40 min run, and cold Lipofectamine is more viscous - which lands on the
# smallest and least accurate draw in the protocol. 10 C is well below the
# point where an hour matters for siRNA and causes neither problem.
TEMP_C = 10
#TUBE_LABWARE = "e14151500starlab_24_tuberack_1500ul"
TUBE_LABWARE = "opentrons_24_aluminumblock_nest_1.5ml_screwcap"
TUBE_LABWARE_ON_MODULE = "opentrons_24_aluminumblock_nest_1.5ml_screwcap"
#TUBE_LABWARE_ON_MODULE = "opentrons_24_aluminumblock_nest_1.5ml_snapcap"

# ---- Pipettes ---------------------------------------------------------------
P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# ---- Tube rack: one job per row ---------------------------------------------
# Row A  everything that is not a targeting siRNA
# Rows B and C  the twelve targeting siRNAs, B1 = siRNA-01
# Row D (+ A5, A6)  free. At 12 siRNAs the master mix never exceeds 869 uL,
#                   so TUBE_MIX alone holds it. Going back to 20 changes that.
TUBE_LIPO, TUBE_MIX, TUBE_WATER, TUBE_SCRAMBLED = "A1", "A2", "A3", "A4"
SIRNA_POSITIONS = ["%s%d" % (r, i) for r in "BC" for i in range(1, 7)]

# ---- Waste: spread across channels -----------------------------------------
# Waste costs no dead volume, so more channels is free. One channel taking the
# lot rises past the dispense height and the tip starts dipping into spent
# medium and carrying it back out.
WASTE_CHANNELS = ["A%d" % i for i in range(1, 7)]
# 2.5 mL stands 4.3 mm deep in a channel this wide, and the tip dispenses
# 21.8 mm above that. Six channels take 15 mL, enough headroom for 20 siRNAs
# later. Raising this does not save anything - waste channels cost nothing.
WASTE_FILL_MAX = 2500.0

# ---- Reservoir: the two liquids at opposite ends ----------------------------
GROWTH_CHANNELS, OPTIMEM_CHANNELS = ["A1", "A2"], ["A12", "A11"]
RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH = 500.0, 3.0   # uL, mm
RESERVOIR_FILL_MAX = 14000.0

# ---- Plate map ---------------------------------------------------------------
# Up to 12 conditions: ONE CONDITION PER COLUMN, replicates down the rows. The
# plate reads left to right and nothing is stranded.
# Above 12: conditions go down the rows in blocks of `reps` columns, because
# the plate runs out of columns.
FIRST_COLUMN, PREP_FIRST_COLUMN, ROWS_PER_BLOCK = 2, 1, 8

# ---- Volumes ----------------------------------------------------------------
EXCESS = 1.15
# PREP_DEAD is what stays in a prep well, and it is not free: the tip
# aspirates at PREP_FLOOR_Z, and in a FLAT 96-well 0.5 mm is already 18 uL.
# Too small a dead volume and the last dose of each condition is drawn with
# the tip orifice at the surface. The preflight checks this.
PREP_DEAD, TUBE_DEAD, TUBE_LOAD_STEP = 30.0, 15.0, 5.0
P20_MIN, P20_CAP = 1.0, 19.5
P300_MIN, P300_CAP = 20.0, 299.5

# ---- Handling ---------------------------------------------------------------
ASPIRATE_RATE, BULK_RATE, GENTLE_RATE = 0.4, 1.0, 0.3
# The dose is released in air above the rim and has to fall as a drop. At full
# plunger speed a P20 jets and the liquid sprays off the medium surface.
DISPENSE_RATE = 0.5
SUBMERGE = 2.0             # mm under the surface a tip aims for
DISPENSE_FROM_TOP = -2.0   # mm below the rim for bulk dispensing
MIN_Z = 1.0                # lowest aim anywhere
# The prep plate holds no cells and its floor is flat, so the tip can go
# lower there than over a monolayer. Jog it once before trusting it.
PREP_FLOOR_Z = 0.5
TOUCH_SPEED = 20           # mm/s
# Mixing, as (passes over the volume, cap on strokes). Complexes get fewer
# because every pass through the tip orifice shears them.
MIX_LIPID, MIX_COMPLEX, MIX_MIN = (2.0, 25), (1.5, 12), 3


def add_parameters(parameters):
    parameters.add_int(variable_name="n_sirna", display_name="Number of siRNAs",
                       description="Targeting siRNAs, loaded B1 onward",
                       default=12, minimum=1, maximum=12)
    parameters.add_int(variable_name="replicates",
                       display_name="Replicate wells per condition",
                       default=3, minimum=1, maximum=3)
    parameters.add_bool(variable_name="temp_module",
                        display_name="Temperature Module on the deck",
                        description=("Yes ONLY if the module is really in "
                                     "slot %d. Wrong = crash." % TUBE_SLOT),
                        default=False)
    parameters.add_float(variable_name="sirna_ul",
                         display_name="siRNA per well (uL)",
                         description="Of the working stock. 0.12 x target_nM / stock_uM",
                         default=1.3, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(variable_name="reagent_ul",
                         display_name="Lipofectamine per well (uL)",
                         default=0.2, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(variable_name="dose_ul", display_name="Dose per well (uL)",
                         description="Complex onto the cells, one P20 aspiration",
                         default=20.0, minimum=5.0, maximum=20.0, unit="uL")
    parameters.add_float(variable_name="well_target_ul",
                         display_name="Medium left on cells (uL)",
                         description="After the change; the top-up follows",
                         default=100.0, minimum=40.0, maximum=300.0, unit="uL")
    parameters.add_float(variable_name="arrival_ul",
                         display_name="Medium cells arrive in (uL)",
                         default=200.0, minimum=50.0, maximum=350.0, unit="uL")
    parameters.add_int(variable_name="stand_min",
                       display_name="Lipid stand time (min)",
                       default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(variable_name="incubation_min",
                       display_name="Complex incubation (min)",
                       default=20, minimum=1, maximum=60, unit="min")
    for var, name, desc in [
            ("use_scrambled", "Scrambled control", None),
            ("use_vehicle", "Water vehicle control", None),
            ("use_reagent_only", "Reagent-only control", None),
            ("use_untreated", "Untransfected control",
             "Medium change only. No lipid, no siRNA."),
            ("mix_sirna", "Mix after adding siRNA", "Good practice, not crucial")]:
        kw = {"description": desc} if desc else {}
        parameters.add_bool(variable_name=var, display_name=name, default=True, **kw)


def run(protocol: protocol_api.ProtocolContext):

    p, say, reps = protocol.params, protocol.comment, protocol.params.replicates

    # ---- Deck ---------------------------------------------------------------
    # Slot layout:  10 -       11 -        12 trash
    #                7 tubes    8 -         9 -
    #                4 waste    5 reservoir 6 P300 tips
    #                1 cells    2 prep      3 P20 tips
    # Waste sits directly above the cells plate: spent medium travels one slot
    # up the left column with nothing underneath the path.
    cells = protocol.load_labware("costar3370flatbottomtransparent_96_wellplate_200ul", 1)
    prep = protocol.load_labware("costar3370flatbottomtransparent_96_wellplate_200ul", 2)
    tips20 = protocol.load_labware("opentrons_96_tiprack_20ul", 3)
    waste = protocol.load_labware("4ti0131_12_reservoir_21000ul", 4)
    reservoir = protocol.load_labware("4ti0131_12_reservoir_21000ul", 5)
    tips300 = protocol.load_labware("opentrons_96_tiprack_300ul", 6)
    if p.temp_module:
        temp = protocol.load_module("temperature module gen2", TUBE_SLOT)
        tubes = temp.load_labware(TUBE_LABWARE_ON_MODULE)
        temp.set_temperature(TEMP_C)
    else:
        tubes = protocol.load_labware(TUBE_LABWARE, TUBE_SLOT)
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=[tips300])
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=[tips20])

    waste_wells = [waste[ch] for ch in WASTE_CHANNELS]
    try:
        trash_well = protocol.fixed_trash.wells()[0]
    except (AttributeError, IndexError):
        trash_well = None

    def area(w):
        """Floor area of a well, read off the labware definition."""
        if getattr(w, "diameter", None):
            return math.pi * (w.diameter / 2.0) ** 2
        return w.length * w.width

    cells_area = area(cells["A1"])
    prep_area = area(prep["A1"])
    res_area = area(reservoir[GROWTH_CHANNELS[0]])
    tube_max = tubes["A1"].max_volume

    # ---- Conditions ---------------------------------------------------------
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
    dosed = [c for c in conditions if c["kind"] != "untreated"]
    sourced = [c for c in conditions if c["source"] is not None]
    n_wells, n_dosed_wells = n_cond * reps, len(dosed) * reps
    n_cols, n_rows = len(cells.columns()), len(cells.rows())

    # ---- Plate map ----------------------------------------------------------
    # One condition per column while they fit. Below 13 conditions this wastes
    # nothing and reads left to right; the row-block scheme only earns itself
    # when there are more conditions than the plate has columns.
    one_per_column = n_cond <= n_cols and reps <= n_rows
    if one_per_column:
        # Shift right by FIRST_COLUMN as an evaporation buffer if it still fits.
        start = FIRST_COLUMN - 1 if FIRST_COLUMN - 1 + n_cond <= n_cols else 0
        for c_i, c in enumerate(conditions):
            c["number"] = c_i + 1
            c["dests"] = [cells.rows()[r][start + c_i] for r in range(reps)]
            c["prep"] = (None if c["kind"] == "untreated"
                         else prep.rows()[0][c_i])
    else:
        n_blocks = int(math.ceil(n_cond / float(ROWS_PER_BLOCK)))
        last_column = FIRST_COLUMN - 1 + n_blocks * reps
        if last_column > n_cols:
            raise RuntimeError(
                "%d conditions x %d replicates need columns %d-%d; the plate "
                "has %d. Lower replicates or n_sirna, or drop a control."
                % (n_cond, reps, FIRST_COLUMN, last_column, n_cols))
        if PREP_FIRST_COLUMN - 1 + n_blocks > len(prep.columns()):
            raise RuntimeError("Too many conditions for the prep plate.")
        for c_i, c in enumerate(conditions):
            block, row = divmod(c_i, ROWS_PER_BLOCK)
            first = FIRST_COLUMN - 1 + block * reps
            c["number"] = c_i + 1
            c["dests"] = [cells.rows()[row][first + k] for k in range(reps)]
            c["prep"] = (None if c["kind"] == "untreated"
                         else prep.rows()[row][PREP_FIRST_COLUMN - 1 + block])

    exchange_wells = [w for c in conditions for w in c["dests"]]
    # Column index -> the wells of that column this run touches. The medium
    # change walks this, so it works for either layout.
    cols_in_use = {}
    for w in exchange_wells:
        cols_in_use.setdefault(int(w.well_name[1:]) - 1, []).append(w)

    # ---- Volumes ------------------------------------------------------------
    # Each complex = siRNA arm + lipid arm, each half the dose.
    arm_per_well = p.dose_ul / 2.0
    # What has to stay in a prep well is geometry, not a preference: the tip
    # aspirates at PREP_FLOOR_Z, so whatever is left after the last dose must
    # stand deeper than that. Derived from the loaded labware, so it is right
    # for a flat Costar and for a V-bottom plate alike, at any replicate count.
    prep_dead = max(PREP_DEAD, round((PREP_FLOOR_Z + 0.5) * prep_area
                                     - p.dose_ul * reps * (EXCESS - 1) + 0.5, 1))
    complex_ul = round(p.dose_ul * reps * EXCESS + prep_dead, 1)
    arm_ul = round(complex_ul / 2.0, 1)
    sirna_draw = round(arm_ul * (p.sirna_ul / arm_per_well), 2)
    optimem_in_arm = round(arm_ul - sirna_draw, 2)

    mix_total = round(arm_ul * len(dosed) * EXCESS + TUBE_DEAD, 1)
    reagent_neat = round(mix_total * (p.reagent_ul / arm_per_well), 2)
    optimem_in_mix = round(mix_total - reagent_neat, 2)

    # Medium change: what REMOVE_Z leaves behind is set by the floor area, not
    # by a setting. You say what you want left; the top-up follows.
    residual_ul = round(REMOVE_Z * cells_area, 1)
    remove_ul = round(max(0.0, p.arrival_ul - residual_ul), 1)
    topup_ul = round(p.well_target_ul - residual_ul, 1)

    # What is left in a prep well once every replicate has been drawn.
    final_prep_ul = round(complex_ul - p.dose_ul * reps, 1)

    n_reagent_only = sum(1 for c in conditions if c["kind"] == "reagent_only")
    optimem_total = round(optimem_in_arm * len(sourced)
                          + arm_ul * n_reagent_only + optimem_in_mix, 1)
    growth_total = round(max(0.0, topup_ul) * n_wells * EXCESS, 1)
    waste_total = round(remove_ul * n_wells, 1)

    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, TUBE_LOAD_STEP)
    lipo_load = roundup(reagent_neat + TUBE_DEAD, TUBE_LOAD_STEP)

    # Reservoir: how much to pour per channel.
    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel = max(1.0, RESERVOIR_FILL_MAX - res_dead)

    def channel_plan(total, available):
        n = min(max(1, int(math.ceil(total / per_channel))), max(1, len(available)))
        return n, min(RESERVOIR_FILL_MAX, roundup(total / n + res_dead, 500))

    n_growth_ch, growth_load = channel_plan(growth_total, GROWTH_CHANNELS)
    n_optimem_ch, optimem_load = channel_plan(optimem_total, OPTIMEM_CHANNELS)
    # Top-ups are drawn whole, so count how many fit in what was poured.
    topups_available = (n_growth_ch * int((growth_load - res_dead + 0.05) // topup_ul)
                        if topup_ul > 0 else n_wells)
    growth_used = GROWTH_CHANNELS[:n_growth_ch]
    optimem_used = OPTIMEM_CHANNELS[:n_optimem_ch]

    # ---- Liquid level in every vessel, used to aim the tip -------------------
    # Keyed by Well object, not name: several labware have a well called "A1".
    mix_tube = tubes[TUBE_MIX]
    growth_wells = [reservoir[ch] for ch in growth_used]
    optimem_wells = [reservoir[ch] for ch in optimem_used]
    for c in sourced:
        c["src"] = tubes[c["source"]]

    level = {tubes[TUBE_LIPO]: lipo_load, tubes[TUBE_WATER]: sirna_load}
    level[mix_tube] = 0.0
    level.update({c["src"]: sirna_load for c in sourced if c["kind"] == "sirna"})
    level.update({w: growth_load for w in growth_wells})
    level.update({w: optimem_load for w in optimem_wells})
    level.update({c["prep"]: 0.0 for c in dosed})
    level.update({w: 0.0 for w in waste_wells})
    n_waste_ch = min(len(waste_wells),
                     max(1, int(math.ceil(waste_total / WASTE_FILL_MAX))))

    exchange_min = n_wells * SECONDS_PER_EXCHANGE_WELL / 60.0
    # Two tips per column for the interleaved change, plus the bulk and
    # per-condition tips.
    tips300 = 2 * len(cols_in_use) + 2 + len(dosed)
    tips20 = len(sourced) + 1 + len(dosed)

    # ---- Preflight: refuse a run that cannot work, before touching cells ----
    want = p.sirna_ul * 5.0 / max(sirna_draw, 0.01)
    checks = [
        (sirna_draw >= P20_MIN,
         "siRNA draw is %.2f uL, under the P20's %.1f uL minimum. Fewer "
         "replicates make it worse. Use a stock ~%.0fx weaker (about %.2f uL "
         "per well)."
         % (sirna_draw, P20_MIN, want / max(p.sirna_ul, 0.01), want)),
        (reagent_neat >= P20_MIN,
         "Lipofectamine draw is %.2f uL, under the P20's minimum. Run more "
         "conditions or replicates." % reagent_neat),
        (min(optimem_in_arm, arm_ul, topup_ul) >= P300_MIN,
         "The P300 would meter %.1f uL, under its %.0f uL minimum. Raise "
         "replicates, the dose, or the medium left on cells."
         % (min(optimem_in_arm, arm_ul, topup_ul), P300_MIN)),
        (p.sirna_ul < arm_per_well and p.reagent_ul < arm_per_well,
         "siRNA or Lipofectamine per well does not fit a %.2f uL arm."
         % arm_per_well),
        (complex_ul <= prep["A1"].max_volume,
         "A complex is %.1f uL, over the %.0f uL prep well."
         % (complex_ul, prep["A1"].max_volume)),
        # No SUBMERGE check on the complex pool: the dose is drawn with
        # floor_z, a fixed PREP_FLOOR_Z off the bottom, never from a computed
        # surface. The check below is the one that matters, and it is stricter.
        # The last dose of each condition is drawn from an almost-empty well.
        # If what is left stands shallower than the tip aspirates at, the
        # orifice is at the surface and that replicate comes up short.
        (final_prep_ul / prep_area >= PREP_FLOOR_Z + 0.5,
         "After the last dose a prep well holds %.1f uL, standing %.2f mm deep, "
         "but the tip aspirates at %.2f mm. Raise prep_dead to at least %.0f uL, "
         "or use a V-bottom prep plate where 0.5 mm is under a microlitre."
         % (final_prep_ul, final_prep_ul / prep_area, PREP_FLOOR_Z,
            math.ceil((PREP_FLOOR_Z + 0.5) * prep_area
                      - p.dose_ul * reps * (EXCESS - 1)))),
        (mix_total <= tube_max,
         "Master mix is %.0f uL, over the %.0f uL tube. Fewer replicates, or "
         "split it across a second tube." % (mix_total, tube_max)),
        (max(sirna_load, lipo_load) <= tube_max,
         "A source tube would need more than %.0f uL." % tube_max),
        (residual_ul < p.arrival_ul,
         "REMOVE_Z of %.2f mm leaves %.0f uL, but the cells only arrive in "
         "%.0f uL." % (REMOVE_Z, residual_ul, p.arrival_ul)),
        (topup_ul >= P300_MIN,
         "Top-up is %.1f uL (REMOVE_Z leaves %.0f uL), under the P300's "
         "minimum. Lower REMOVE_Z or raise the medium left on cells."
         % (topup_ul, residual_ul)),
        (remove_ul >= P300_MIN,
         "Only %.1f uL would be removed per well, under the P300's minimum."
         % remove_ul),
        (p.well_target_ul + p.dose_ul <= cells["A1"].max_volume,
         "%.0f uL after the change plus a %.0f uL dose is over the %.0f uL "
         "well." % (p.well_target_ul, p.dose_ul, cells["A1"].max_volume)),
        (topups_available >= n_wells,
         "Growth medium runs out: the reservoir holds %d top-ups, the run "
         "needs %d. Use fewer wells or less medium on the cells."
         % (topups_available, n_wells)),
        (waste_total <= len(waste_wells) * min(WASTE_FILL_MAX,
                                               waste_wells[0].max_volume),
         "The run sends %.1f mL to waste across %d channel(s) capped at "
         "%.1f mL each. Add channels to WASTE_CHANNELS."
         % (waste_total / 1000.0, len(waste_wells),
            min(WASTE_FILL_MAX, waste_wells[0].max_volume) / 1000.0)),
        (tips300 <= 96, "Need %d P300 tips; one rack holds 96." % tips300),
        (tips20 <= 96, "Need %d P20 tips; one rack holds 96." % tips20),
        (MEDIUM_CHANGE_FIRST or exchange_min <= p.incubation_min,
         "Medium change takes ~%.0f min, longer than the %d min incubation. "
         "Raise it or set MEDIUM_CHANGE_FIRST = True."
         % (exchange_min, p.incubation_min)),
    ]
    problems = [msg for ok, msg in checks if not ok]
    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- Bench sheet --------------------------------------------------------
    # Every position carries its slot. Four labware on this deck have a well
    # called A1, and a bare "A1" in a load list is how a reagent ends up in the
    # wrong vessel.
    say("=" * 70)
    say("%d conditions x %d replicate(s) = %d wells, %.1f uL dose%s"
        % (n_cond, reps, n_wells, p.dose_ul,
           "  [tube rack at %d C]" % TEMP_C if p.temp_module else ""))
    say("LOAD, tube rack slot %d  (row A = controls, B1 = siRNA-01)" % TUBE_SLOT)
    say("  S%d:%-3s neat Lipofectamine, %.0f uL" % (TUBE_SLOT, TUBE_LIPO, lipo_load))
    for c in sourced:
        say("  S%d:%-3s %s, %.0f uL" % (TUBE_SLOT, c["source"], c["name"], sirna_load))
    say("  S%d:%-3s LEAVE EMPTY, the robot fills the master mix"
        % (TUBE_SLOT, TUBE_MIX))
    say("LOAD, reservoir slot 5")
    for ch in growth_used:
        say("  S5:%-4s growth medium, %.0f uL" % (ch, growth_load))
    for ch in optimem_used:
        say("  S5:%-4s Opti-MEM, %.0f uL" % (ch, optimem_load))
    say("EMPTY: waste S4 channels %s (%.1f mL total), prep plate S2."
        % ("/".join(WASTE_CHANNELS[:n_waste_ch]), waste_total / 1000.0))
    say("       Cells S1 arrive in %.0f uL." % p.arrival_ul)
    say("PLATE MAP, slot 1  (number = condition, . = unused)")
    grid = {w.well_name: c["number"] for c in conditions for w in c["dests"]}
    say("     " + " ".join("%3d" % i for i in range(1, n_cols + 1)))
    for r_i, row in enumerate(cells.rows()):
        say(("  %s  " % "ABCDEFGH"[r_i]
             + " ".join("%3s" % grid.get(w.well_name, ".") for w in row)).rstrip())
    for c in conditions:
        say("  %2d %-15s prep %-4s -> %s"
            % (c["number"], c["name"],
               c["prep"].well_name if c["prep"] else "-",
               ", ".join(w.well_name for w in c["dests"])))
    say("Medium change: remove %.0f uL, REMOVE_Z leaves ~%.0f uL, top up %.1f uL "
        "-> %.0f uL per well. Column by column."
        % (remove_ul, residual_ul, topup_ul, p.well_target_ul))
    say("siRNA draw %.2f uL per tube. Dose %.1f uL as ONE drop at rate %.2f."
        % (sirna_draw, p.dose_ul, DISPENSE_RATE))
    say("Tips: %d P20, %d P300." % (tips20, tips300))
    say("=" * 70)

    # ---- Helpers ------------------------------------------------------------
    # ---- Travel ------------------------------------------------------------
    # at[mount] remembers which labware the pipette is standing over. Crossing
    # to a different one is the only move that can hit something in between,
    # so that is the only move forced up to SAFE_Z. Moves within one labware
    # (well to well on a plate) stay low and stay fast.
    at = {}

    def hop(pip, w):
        lw = w.parent
        if at.get(pip.mount) is not lw:
            pip.move_to(w.top(), minimum_z_height=SAFE_Z)
            at[pip.mount] = lw

    def pick(pip):
        rack = pip.tip_racks[0]
        pip.move_to(rack.wells()[0].top(), minimum_z_height=SAFE_Z)
        at[pip.mount] = rack
        pip.pick_up_tip()

    def done(pip):
        if trash_well is not None:
            pip.move_to(trash_well.top(), minimum_z_height=SAFE_Z)
        at[pip.mount] = None
        pip.drop_tip()

    def wait(minutes):
        if minutes > 0:
            protocol.delay(minutes=minutes)

    # Where the tip aims inside a vessel, given how much will be left in it.
    # Flat wells and channels: SUBMERGE under the surface, never below MIN_Z.
    def flat_z(ul, a):
        return MIN_Z if ul <= 0 else max(MIN_Z, ul / a - SUBMERGE)

    prep_z = lambda ul: flat_z(ul, prep_area)
    res_z = lambda ul: flat_z(ul, res_area)
    tube_z = lambda ul: MIN_Z           # tubes: 1 mm off the floor, any shape
    floor_z = lambda ul: PREP_FLOOR_Z   # complexes are drawn from the bottom

    def take(pip, w, volume, z, rate=ASPIRATE_RATE, touch=True):
        """Aspirate from a tracked well, then touch off the outside of the tip."""
        after = level[w] - volume
        if after < -0.05:
            raise RuntimeError("%s: asked for %.2f uL, %.2f left."
                               % (w.well_name, volume, level[w]))
        hop(pip, w)
        pip.aspirate(volume, w.bottom(z(after)), rate=rate)
        if touch:
            protocol.delay(seconds=1)
            pip.touch_tip(w, v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        level[w] = after

    def give(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Dispense under the surface it will have afterwards (no foaming)."""
        after = level[w] + volume
        hop(pip, w)
        pip.dispense(volume, w.bottom(z(after)), rate=rate, push_out=0)
        level[w] = after

    def split_equal(volume, cap):
        if volume <= 0:
            return []
        n = max(1, int(math.ceil(volume / cap)))
        return [volume / n] * n

    def prewet(pip, w, volume, z, rate=ASPIRATE_RATE):
        """Aspirate and return once, before the first real draw. A dry tip
        holds liquid back on its inner wall, so the first dispense from a
        fresh tip comes up short. Net zero, so no level moves."""
        hop(pip, w)
        aim = w.bottom(z(level[w] - volume))
        pip.aspirate(volume, aim, rate=rate)
        pip.dispense(volume, aim, rate=rate)

    def prewet_from(pip, volume, pool):
        """Same, on whichever reservoir channel will serve the first draw."""
        src = next((w for w in pool if level[w] - res_dead >= volume - 0.05), None)
        if src is not None:
            prewet(pip, src, volume, res_z, BULK_RATE)

    def bulk(pip, dest, volume, pool):
        """Reservoir to well, released below the rim without touching liquid,
        so one tip can serve many wells."""
        for this in split_equal(volume, P300_CAP):
            src = next((w for w in pool if level[w] - res_dead >= this - 0.05), None)
            if src is None:
                raise RuntimeError("Reservoir ran out; pour more.")
            take(pip, src, this, res_z, rate=BULK_RATE, touch=False)
            hop(pip, dest)
            pip.dispense(this, dest.top(DISPENSE_FROM_TOP), rate=BULK_RATE)
            pip.blow_out(dest.top(DISPENSE_FROM_TOP))
            if dest in level:
                level[dest] += this

    def mix_well(pip, w, z, pre_complex):
        """Draw from the floor, return under the surface. Complexes get fewer
        strokes, since every pass is shear."""
        vol = level[w]
        stroke = min(vol * 0.5, (pip.max_volume - 0.5) * 0.8)
        if stroke < 1.0:
            return
        passes, cap = MIX_LIPID if pre_complex else MIX_COMPLEX
        hop(pip, w)
        for _ in range(min(cap, max(MIX_MIN, int(math.ceil(passes * vol / stroke))))):
            pip.aspirate(stroke, w.bottom(MIN_Z), rate=GENTLE_RATE)
            pip.dispense(stroke, w.bottom(z(level[w])), rate=GENTLE_RATE, push_out=0)

    def change_medium():
        """Column by column: drain, then refill, before moving on. Draining
        the whole plate first would leave the first column sitting at ~%.0f uL
        for as long as the whole drain takes. Two tips per column - a tip that
        has touched spent medium must never go near the clean reservoir."""
        for col in sorted(cols_in_use):
            col_wells = cols_in_use[col]
            pick(p300)
            for w in col_wells:
                for this in split_equal(remove_ul, P300_CAP):
                    hop(p300, w)
                    p300.aspirate(this, w.bottom(REMOVE_Z), rate=ASPIRATE_RATE)
                    wst = next((x for x in waste_wells
                                if level[x] + this <= WASTE_FILL_MAX), None)
                    if wst is None:
                        raise RuntimeError("Waste full; add WASTE_CHANNELS.")
                    hop(p300, wst)
                    p300.dispense(this, wst.top(-5.0), rate=BULK_RATE)
                    p300.blow_out(wst.top(-5.0))
                    level[wst] += this
            done(p300)
            pick(p300)
            prewet_from(p300, topup_ul, growth_wells)
            for w in col_wells:
                bulk(p300, w, topup_ul, growth_wells)
            done(p300)

    # ---- 0. Medium change first (optional) ----------------------------------
    if MEDIUM_CHANGE_FIRST:
        say(">> 0. Medium change, column by column")
        change_medium()

    # ---- 1. Opti-MEM into prep wells and master-mix tube(s), one tip --------
    say(">> 1. Opti-MEM into %d prep well(s) and the master mix" % len(dosed))
    pick(p300)
    prewet_from(p300, optimem_in_arm, optimem_wells)
    for c in dosed:
        # reagent-only gets Opti-MEM in place of siRNA, so volumes still match
        bulk(p300, c["prep"],
             arm_ul if c["kind"] == "reagent_only" else optimem_in_arm,
             optimem_wells)
    bulk(p300, mix_tube, optimem_in_mix, optimem_wells)
    done(p300)

    # ---- 2. siRNA / scrambled / water into prep wells, fresh tip each -------
    say(">> 2. siRNA and vehicle, %.2f uL each, fresh tip" % sirna_draw)
    for c in sourced:
        w = c["prep"]
        pick(p20)
        prewet(p20, c["src"], sirna_draw, tube_z)
        take(p20, c["src"], sirna_draw, tube_z)
        give(p20, w, sirna_draw, prep_z)
        if p.mix_sirna:
            p20.mix(2, min(P20_CAP, level[w] * 0.4), w.bottom(PREP_FLOOR_Z),
                    rate=ASPIRATE_RATE)
        p20.blow_out(w.top(DISPENSE_FROM_TOP))
        done(p20)

    # ---- 3. Lipid master mix, then stand ------------------------------------
    say(">> 3. Master mix: %.2f uL neat Lipofectamine" % reagent_neat)
    lipo = tubes[TUBE_LIPO]
    pick(p20)
    for this in split_equal(reagent_neat, P20_CAP):
        prewet(p20, lipo, this, tube_z)
        take(p20, lipo, this, tube_z)
        give(p20, mix_tube, this, tube_z)
    done(p20)
    pick(p300)
    mix_well(p300, mix_tube, tube_z, pre_complex=True)
    done(p300)
    wait(p.stand_min)

    # ---- 4. Master mix into every prep well, one tip per condition ----------
    say(">> 4. Combining, %.1f uL into each of %d condition(s)"
        % (arm_ul, len(dosed)))
    for c in dosed:
        pick(p300)
        for this in split_equal(arm_ul, P300_CAP):
            take(p300, mix_tube, this, tube_z)
            give(p300, c["prep"], this, prep_z)
        mix_well(p300, c["prep"], prep_z, pre_complex=False)
        done(p300)

    # ---- 5. Incubation (medium change inside it unless already done) --------
    if MEDIUM_CHANGE_FIRST:
        wait(p.incubation_min)
    else:
        say(">> 5. Incubation, with the medium change inside it")
        change_medium()
        wait(max(0.0, p.incubation_min - exchange_min))

    # ---- 6. Delivery: one aspiration from the floor, one drop above rim -----
    say(">> 6. Delivering %.1f uL to %d well(s), one drop each"
        % (p.dose_ul, n_dosed_wells))
    for c in dosed:
        pick(p20)
        for w in c["dests"]:
            take(p20, c["prep"], p.dose_ul, floor_z)
            p20.dispense(p.dose_ul, w.top(DELIVER_Z_FROM_TOP), rate=DISPENSE_RATE)
            p20.blow_out(w.top(DELIVER_Z_FROM_TOP))
        done(p20)
    say("DONE: %d wells exchanged, %d dosed, %d untransfected."
        % (n_wells, n_dosed_wells, n_wells - n_dosed_wells))

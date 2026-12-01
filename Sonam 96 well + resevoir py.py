"""
Transfection complex preparation and delivery - OT-2, 96-well
Team X, MRes SSB Opentrons Hackathon 2026. Client: Maria Weinert, Skene lab.

The chain is the client's own: dilute nucleic acid and transfection reagent
separately, let the reagent stand, combine the two arms so complexes form,
hold one incubation, then add the result to the cells.

Both arms are prepared for EVERY condition before any are combined, so each
condition waits the same incubation. Prepared one at a time, the first would
reach the cells after 20 min and the last much later, and complex age affects
efficiency - a scheduling artefact that looks like a biological result.

SCALED DOWN BY TEN from the 12-well protocol, as the client suggested:

    per well    siRNA 0.2 uL | reagent 0.2 uL | medium 10 uL per arm
                dose 20.4 uL, onto 100 uL of medium already on the cells

Three things break when you divide by ten, and most of this file is the
answer to them.

 1. Nothing can be pipetted at 0.2 uL. Neat liquid is drawn once per
    condition (siRNA) or once per run (reagent) into a master mix, so the
    smallest real draw is a few microlitres rather than a fifth of one.
    Where even that lands under the P20's 1 uL floor the preflight stops the
    run and says which number to change.

 2. A tip dipped 9 mm into a tube carries a film on its outside. Against a
    204 uL dose that was a rounding error; against 20.4 uL it is percent.
    So the protocol tracks what it believes is in every tube and aims the
    tip just under the surface instead of at a fixed height.

 3. Dropwise is no longer dropwise. A pendant drop of aqueous liquid from a
    P20 tip is something like 10-15 uL - below that, surface tension holds
    the liquid on the tip rather than letting it fall. At 12-well, 204 uL
    over six positions was 34 uL a go and it fell. Here it is 3.4 uL and it
    will not. The default geometry therefore brings the tip inside the well,
    close to the wall and a millimetre and a half above the medium already
    there, and releases around the circumference, so each portion bridges to
    the surface rather than being dropped onto it. `above_rim` reproduces
    the 12-well geometry if you want to watch it fail, and `submerged` is
    the conservative option, at one tip per well.

Medium sits in a 12-channel reservoir on its own slot; everything else stays
in the 1.5 mL rack. Medium is the only liquid here measured in millilitres,
and the only one that is never dispensed into, so it is the only one that can
live in a differently shaped vessel without the rest of the protocol caring.
A reservoir channel's wide floor costs about 1.75 mL of unreachable volume
against 40 uL for a tube, which is the price of being able to prefill a whole
plate for a dye run.

Pipettes: P300 single and P20 single, both on every robot in the Biofoundry.
The P300 multi is the third pipette every robot has and only two mount, but
it cannot aspirate from a tube rack and cannot dispense 3.4 uL, so it has no
part in this chain. See the note printed at the end of the preflight.

Volumes are entered in the Opentrons App before the run, not in this file.
Nobody edits Python to change an experiment.

Dye test: load dye in place of siRNA, buffer everywhere else, switch the
destination prefill on because there are no cells to supply the medium, and
run it unchanged. Same movements, same volumes, same timings.

Not automated: cell plating, the 16 h medium change, the 24-96 h incubation.
"""

import math
from opentrons import protocol_api, types

metadata = {
    "apiLevel": "2.19",
    "protocolName": "Transfection complex prep and delivery (96-well)",
    "author": "Team X, MRes SSB 2026",
}

# =============================================================================
# RUN SETUP - the team sets this before the run; the client never sees it
# =============================================================================

DRY_RUN = False     # tips returned to the rack, delays skipped
CONFIRMED = False   # set True once the deck and labware are checked on the robot

# One entry per condition. sirna_source is a tube in the 1.5 mL rack, or None
# for a reagent-only control, which gets medium in place of siRNA so the lipid
# dose stays identical to every other well. `dye` is printed in the load list
# for a dye run and is ignored otherwise.
CONDITIONS = [
    {"name": "siRNA-TF1",     "sirna_source": "B1", "dye": "bromophenol blue"},
    {"name": "siRNA-TF2",     "sirna_source": "B2", "dye": "xylene cyanol"},
    {"name": "non-targeting", "sirna_source": "B3", "dye": "orange G"},
    {"name": "reagent-only",  "sirna_source": None, "dye": None},
]

DYE_RUN = True      # only changes what the load list prints

DEST_PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul"
TUBE_RACK = "opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap"
TIPS_300, TIPS_20 = "opentrons_96_tiprack_300ul", "opentrons_96_tiprack_20ul"

SLOT_DEST, SLOT_TUBES, SLOT_RESERVOIR = 1, 4, 5
SLOTS_300 = [2]     # add a slot number here if the preflight asks for more
SLOTS_20 = [3]

P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

# Everything that has to be a discrete small volume stays in the 24-tube
# 1.5 mL rack. A Safe-Lock cone is narrow where it matters: a 150 uL complex
# still stands 13 mm deep, so the tip can be aimed under its surface and the
# tube gives nearly all of it back.
REAGENT_TUBE = "D1"                                   # neat reagent, you load
REAGENT_MIX_TUBE = "D2"                               # protocol fills
COMPLEX_TUBES = ["C1", "C2", "C3", "C4", "C5", "C6"]  # protocol fills
# A1-A6 are now free: the medium has moved off the rack, to the reservoir.

# Medium, and nothing else, in a 12-channel reservoir on its own slot. Medium
# is the one liquid here measured in millilitres, and the only one that is
# never dispensed into - it is only ever drawn from - which is why it can sit
# in a vessel the rest of the protocol knows nothing about. tube_z(), draw(),
# put(), gentle_mix() and deliver() are untouched by this and still assume a
# Safe-Lock cone, correctly, because they never see the reservoir.
MEDIUM_RESERVOIR = "4ti0131_12_reservoir_21000ul"
MEDIUM_CHANNELS = ["A1", "A2", "A3"]   # used in order, as needed

# A channel cannot be worked down the way a cone can: the floor is wide, so
# the last millimetre of liquid is a lot of microlitres, and the tip cannot be
# aimed under a surface thinner than SUBMERGE. The real floor is computed from
# the channel's own footprint at run time rather than taken from the
# packaging, and printed in the load list, because it is most of what you pour.
RESERVOIR_DEAD = 500.0        # uL, the manufacturer's rough figure
RESERVOIR_MIN_DEPTH = 3.0     # mm of liquid the tip needs to aim into
RESERVOIR_FILL_MAX = 14000.0  # uL working fill of a 15 mL channel

EXCESS = 1.10        # spare master mix so the last well is not short
TUBE_DEAD = 15.0     # uL no pipette gets back out of a 1.5 mL tube
TUBE_MAX = 1500.0
TUBE_FILL_MAX = 1200.0   # leave a 1.5 mL tube some headroom

# Fixed handling. The reagent is a cationic lipid: a surfactant that wets the
# tip wall, foams when pushed hard, and leaves a film. These are deliberately
# gentler than the settings used for a dye dilution series.
SLOW, GENTLE = 0.4, 0.3
MIX_REPS = 3
TOUCH_SPEED = 20     # mm/s; the 60 default flicks liquid off the tip

# 1.5 mL Safe-Lock geometry, for aiming the tip just under the surface. The
# conical bottom holds roughly the first 320 uL in its own 17 mm; above that
# the barrel is 8.7 mm across, so 59.4 uL per mm. Approximate by design: the
# OT-2 cannot see liquid, it can only believe what it put in.
EP_CONE_UL, EP_CONE_MM, EP_BARREL_UL_PER_MM = 320.0, 17.0, 59.4
SUBMERGE = 2.0       # mm the tip sits below the surface it is aiming for
MIN_Z = 1.0          # mm; never lower than this above a tube bottom

ABOVE_RIM_Z = 2.0    # mm above the destination rim, for the `above_rim` mode
ABOVE_RIM_RADIUS = 0.35   # fraction of the well radius, for `above_rim`
WALL_CLEARANCE = 1.5      # mm the tip sits above the medium, for `wall`
TIP_RADIUS, WALL_GAP = 0.75, 0.4   # mm, so the tip clears the well wall

P20_MIN, P20_MAX = 1.0, 20.0
P300_MIN, P300_MAX = 20.0, 300.0


def add_parameters(parameters):
    """The pre-run form in the Opentrons App. Defaults are the client's
    12-well protocol divided by ten, so an unchanged run is her experiment at
    96-well scale."""
    parameters.add_float(
        variable_name="sirna_ul", display_name="siRNA per well (uL)",
        description="Neat siRNA stock per destination well",
        default=0.2, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_int(
        variable_name="sirna_dilution", display_name="siRNA working dilution 1:N",
        description="Enter N if you load a 1:N dilution; the protocol draws N times the volume",
        default=1, minimum=1, maximum=100)
    parameters.add_float(
        variable_name="reagent_ul", display_name="Reagent per well (uL)",
        description="Neat transfection reagent per destination well",
        default=0.2, minimum=0.1, maximum=5.0, unit="uL")
    parameters.add_float(
        variable_name="medium_ul", display_name="Medium per arm per well (uL)",
        description="Opti-MEM in EACH arm, per destination well",
        default=10.0, minimum=2.0, maximum=50.0, unit="uL")
    parameters.add_int(
        variable_name="replicates", display_name="Replicate wells per condition",
        description="How many destination wells each condition fills",
        default=6, minimum=1, maximum=24)
    parameters.add_int(
        variable_name="well_medium_ul", display_name="Medium already in well (uL)",
        description="Medium on the cells when the complex arrives; sets the release height",
        default=100, minimum=20, maximum=300, unit="uL")
    parameters.add_int(
        variable_name="stand_min", display_name="Reagent stand time (min)",
        description="How long the diluted reagent stands before combining",
        default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(
        variable_name="incubation_min", display_name="Complex incubation (min)",
        description="Complex formation time, identical for every condition",
        default=20, minimum=1, maximum=60, unit="min")
    parameters.add_str(
        variable_name="delivery", display_name="Delivery geometry",
        description="Where the complex is released; see the notes printed at the run start",
        choices=[
            {"display_name": "Wall, above the medium", "value": "wall"},
            {"display_name": "Above the rim (12-well)", "value": "above_rim"},
            {"display_name": "Submerged, tip per well", "value": "submerged"},
        ],
        default="wall")
    parameters.add_int(
        variable_name="drops_per_well", display_name="Release points per well",
        description="Positions the dose is split between, spread around the well",
        default=6, minimum=1, maximum=12)
    parameters.add_str(
        variable_name="tip_policy", display_name="Tip policy for delivery",
        description="One tip per well stops a tip that touched the plate returning to the tube",
        choices=[
            {"display_name": "One tip per condition", "value": "per_condition"},
            {"display_name": "One tip per well", "value": "per_well"},
        ],
        default="per_condition")
    parameters.add_bool(
        variable_name="prefill_dest", display_name="Dye test: prefill the plate",
        description="Dye test only: fill each well with the medium volume above, since no cells",
        default=False)


def run(protocol: protocol_api.ProtocolContext):
    if not CONFIRMED and not protocol.is_simulating():
        raise RuntimeError("CONFIRMED is False: check the deck and labware first.")

    p = protocol.params
    n_cond = len(CONDITIONS)
    reps = p.replicates
    mode = p.delivery
    # Submerged means the tip is in the cells' medium, so it can never go back
    # to a shared tube. The policy is forced rather than left to be forgotten.
    tip_each_well = (p.tip_policy == "per_well") or (mode == "submerged")

    # ---- Volumes, all derived from the form. No number is hard-coded. -------
    arm_sirna_per_well = p.sirna_ul + p.medium_ul
    arm_reagent_per_well = p.reagent_ul + p.medium_ul
    dose_per_well = arm_sirna_per_well + arm_reagent_per_well

    # What each complex tube must end up holding: the wells it fills, a margin,
    # and the dead volume no pipette can recover from the bottom of a tube.
    # At 12-well the margin alone covered it; at 20 uL a well, dead volume is
    # most of the shortfall and a percentage cannot describe it.
    cond_target = round(dose_per_well * reps * EXCESS + TUBE_DEAD, 1)
    sirna_arm_total = round(cond_target * arm_sirna_per_well / dose_per_well, 1)
    reagent_arm_total = round(cond_target - sirna_arm_total, 1)

    # The same siRNA mass either way: a 1:N working dilution is drawn at N
    # times the volume and the extra N-1 parts are medium, so that much less
    # medium goes into the arm and the arm volume is unchanged.
    sirna_draw = round(sirna_arm_total * (p.sirna_ul / arm_sirna_per_well)
                       * p.sirna_dilution, 1)
    medium_in_sirna_arm = round(sirna_arm_total - sirna_draw, 1)

    # One reagent master mix for every condition. The second margin is not a
    # duplicate of the first: the first covers the wells each condition must
    # fill, the second covers the draws out of the shared tube.
    reagent_mix_total = round(reagent_arm_total * n_cond * EXCESS + TUBE_DEAD, 1)
    reagent_neat = round(reagent_mix_total * (p.reagent_ul / arm_reagent_per_well), 1)
    medium_in_reagent_mix = round(reagent_mix_total - reagent_neat, 1)

    n_with_sirna = sum(1 for c in CONDITIONS if c["sirna_source"])
    wells_needed = n_cond * reps
    prefill_total = (p.well_medium_ul * wells_needed * 1.05) if p.prefill_dest else 0.0
    total_medium = round(
        medium_in_sirna_arm * n_with_sirna          # arms that carry siRNA
        + sirna_arm_total * (n_cond - n_with_sirna)  # controls, medium instead
        + medium_in_reagent_mix
        + prefill_total, 1)

    def roundup(v, step):
        return math.ceil(v / step) * step

    sirna_load = roundup(sirna_draw + TUBE_DEAD, 5)
    reagent_load = roundup(reagent_neat + TUBE_DEAD, 5)

    # ---- Deck ---------------------------------------------------------------
    dest = protocol.load_labware(DEST_PLATE, SLOT_DEST)
    tubes = protocol.load_labware(TUBE_RACK, SLOT_TUBES)
    reservoir = protocol.load_labware(MEDIUM_RESERVOIR, SLOT_RESERVOIR)
    racks300 = [protocol.load_labware(TIPS_300, s) for s in SLOTS_300]
    racks20 = [protocol.load_labware(TIPS_20, s) for s in SLOTS_20]
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=racks300)
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=racks20)

    cond_names = COMPLEX_TUBES[:n_cond]

    # How many channels, and how much to pour into each. Stated rather than
    # guessed, so the tip can be aimed from the first aspiration. The footprint
    # is read off the labware, so swapping MEDIUM_RESERVOIR for a different
    # trough needs nothing else changed.
    res_well = reservoir[MEDIUM_CHANNELS[0]]
    res_area = (math.pi * (res_well.diameter / 2.0) ** 2
                if getattr(res_well, "diameter", None)
                else res_well.length * res_well.width)
    res_dead = max(RESERVOIR_DEAD, RESERVOIR_MIN_DEPTH * res_area)
    per_channel_usable = RESERVOIR_FILL_MAX - res_dead
    n_medium = max(1, int(math.ceil(total_medium * 1.15
                                    / max(1.0, per_channel_usable))))
    medium_used = MEDIUM_CHANNELS[:n_medium]
    medium_load = min(RESERVOIR_FILL_MAX,
                      roundup(total_medium * 1.15 / max(1, n_medium) + res_dead, 500))

    # What the protocol believes is in each 1.5 mL tube, in uL.
    level = {t: 0.0 for t in COMPLEX_TUBES + [REAGENT_MIX_TUBE]}
    level[REAGENT_TUBE] = reagent_load
    for c in CONDITIONS:
        if c["sirna_source"]:
            level[c["sirna_source"]] = sirna_load

    # The reservoir is tracked on its own, in its own units of belief. It never
    # meets draw(), put() or gentle_mix(), so those keep assuming a cone.
    res_level = {ch: medium_load for ch in medium_used}

    # ---- Geometry, read from the labware rather than assumed ----------------
    dw = dest["A1"]
    if getattr(dw, "diameter", None):
        well_r = dw.diameter / 2.0
        well_area = math.pi * well_r ** 2
    else:
        well_r = min(dw.length, dw.width) / 2.0
        well_area = dw.length * dw.width
    well_depth, well_max = dw.depth, dw.max_volume

    surface_before = p.well_medium_ul / well_area          # mm up the well
    surface_after = (p.well_medium_ul + dose_per_well) / well_area
    wall_r = max(0.0, well_r - TIP_RADIUS - WALL_GAP)
    rim_r = ABOVE_RIM_RADIUS * well_r
    wall_z = min(surface_before + WALL_CLEARANCE, well_depth - 1.0)
    sub_z = max(MIN_Z, surface_before * 0.4)
    touch_z = min(well_depth - 1.0, surface_after + WALL_CLEARANCE)

    cols_each = int(math.ceil(reps / 8.0))

    def wells_for(i):
        """One condition to one column, or to consecutive columns if it needs
        more than eight wells. Replicates then run down a column, which is how
        a plate reader and a multichannel both want to see them."""
        out = []
        for c in range(i * cols_each, (i + 1) * cols_each):
            out.extend(dest.columns()[c])
        return out[:reps]

    # ---- Tip accounting -----------------------------------------------------
    def is20(volume):
        return volume <= P20_MAX

    per_drop = dose_per_well / p.drops_per_well
    deliver_tips = n_cond * (reps if tip_each_well else 1)

    # Delivery is the one place the volume per action is fixed by the dose
    # rather than by what suits a pipette, so the choice gets its own rule.
    # The P300 is at its 20 uL floor and its least accurate there, so the P20
    # keeps the job up to twice its capacity, releasing a point in two equal
    # goes rather than handing a 20 uL dispense to a 300 uL pipette.
    delivery_is_20 = per_drop <= P20_MAX * 2

    # How the dose will be split between aspirations, and whether the smallest
    # of them is something the delivery pipette can actually measure.
    deliv_max, deliv_min = ((P20_MAX, P20_MIN) if delivery_is_20
                            else (P300_MAX, P300_MIN))
    deliv_loads = max(1, int(math.ceil(dose_per_well / (deliv_max - 0.5))))
    deliv_load_v = dose_per_well / deliv_loads
    charges = [
        (is20(min(p.well_medium_ul, P300_MAX)), 1 if p.prefill_dest else 0),
        (False, 1), (True, 1),                       # medium phase, one each
        (is20(sirna_draw), n_with_sirna),            # siRNA
        (is20(reagent_neat), 1),                     # neat reagent
        (is20(reagent_mix_total * 0.5), 1),          # mixing the master mix
        (is20(min(reagent_arm_total, P300_MAX)), n_cond),   # combining
        (delivery_is_20, deliver_tips),              # delivery
    ]
    tips20_needed = sum(n for small, n in charges if small)
    tips300_needed = sum(n for small, n in charges if not small)

    # ---- Preflight. Fail now, not halfway through a plate of cells. ---------
    # The medium is a separate labware now, so it cannot clash with a rack
    # position and is not part of this check.
    positions = ([REAGENT_TUBE, REAGENT_MIX_TUBE] + cond_names
                 + [c["sirna_source"] for c in CONDITIONS if c["sirna_source"]])
    clashes = sorted({x for x in positions if positions.count(x) > 1})

    problems, notes = [], []
    for ok, msg in [
        (wells_needed <= len(dest.wells()),
         "Need %d wells, %s has %d. Reduce replicates or conditions."
         % (wells_needed, DEST_PLATE, len(dest.wells()))),
        (n_cond * cols_each <= len(dest.columns()),
         "%d conditions at %d column(s) each needs %d columns, the plate has %d."
         % (n_cond, cols_each, n_cond * cols_each, len(dest.columns()))),
        (n_cond <= len(COMPLEX_TUBES),
         "%d conditions but only %d tubes listed in COMPLEX_TUBES."
         % (n_cond, len(COMPLEX_TUBES))),
        (n_medium <= len(MEDIUM_CHANNELS),
         "Medium needs %d reservoir channel(s) at %.2f mL usable each, only %d "
         "listed in MEDIUM_CHANNELS."
         % (n_medium, per_channel_usable / 1000.0, len(MEDIUM_CHANNELS))),
        (per_channel_usable > 0,
         "A channel of this reservoir holds %.1f mL to the working fill but needs "
         "%.2f mL just to reach %.1f mm of depth. This labware is too shallow for "
         "the protocol to aim into."
         % (RESERVOIR_FILL_MAX / 1000.0, res_dead / 1000.0, RESERVOIR_MIN_DEPTH)),
        (not clashes,
         "A tube position is assigned to more than one thing: %s" % ", ".join(clashes)),
        (sirna_draw >= P20_MIN or n_with_sirna == 0,
         "siRNA draw is %.2f uL per condition, under the P20 minimum of %.1f. At "
         "96-well scale this is the usual sticking point: load a 1:%d working "
         "dilution and set the dilution field, which makes the draw %.1f uL, or "
         "raise replicates."
         % (sirna_draw, P20_MIN, max(2, int(math.ceil(P20_MIN * 2 / max(sirna_draw, 0.01)))),
            sirna_draw * max(2, int(math.ceil(P20_MIN * 2 / max(sirna_draw, 0.01)))))),
        (medium_in_sirna_arm >= 0,
         "A 1:%d dilution means drawing %.1f uL into an arm that is only %.1f uL. "
         "Use a weaker dilution." % (p.sirna_dilution, sirna_draw, sirna_arm_total)),
        (reagent_neat >= P20_MIN,
         "Reagent draw is %.2f uL, under the P20 minimum of %.1f. Run more "
         "conditions or replicates, or prepare an intermediate dilution."
         % (reagent_neat, P20_MIN)),
        (cond_target <= TUBE_MAX,
         "Complex per condition is %.0f uL, over the %.0f uL tube."
         % (cond_target, TUBE_MAX)),
        (reagent_mix_total <= TUBE_MAX,
         "Reagent master mix is %.0f uL, over the %.0f uL tube. Split it or run "
         "fewer conditions." % (reagent_mix_total, TUBE_MAX)),
        (p.well_medium_ul + dose_per_well <= well_max,
         "%.0f uL already in the well plus a %.0f uL dose is over the %.0f uL well."
         % (p.well_medium_ul, dose_per_well, well_max)),
        (medium_load <= RESERVOIR_FILL_MAX,
         "Each channel would need %.2f mL, over the %.1f mL working fill. Add "
         "positions to MEDIUM_CHANNELS."
         % (medium_load / 1000.0, RESERVOIR_FILL_MAX / 1000.0)),
        (medium_load / res_area <= res_well.depth - 1.0,
         "%.2f mL stands %.1f mm deep in a channel only %.1f mm tall."
         % (medium_load / 1000.0, medium_load / res_area, res_well.depth)),
        (tips20_needed <= 96 * len(racks20),
         "Need %d P20 tips, %d rack(s) loaded. Add a slot to SLOTS_20."
         % (tips20_needed, len(racks20))),
        (tips300_needed <= 96 * len(racks300),
         "Need %d P300 tips, %d rack(s) loaded. Add a slot to SLOTS_300."
         % (tips300_needed, len(racks300))),
        (wall_r > 0.5,
         "A %.2f mm tip does not fit a well of radius %.2f mm with any clearance."
         % (TIP_RADIUS, well_r)),
        (rim_r <= well_r - TIP_RADIUS - WALL_GAP or mode != "above_rim",
         "Release radius %.2f mm will not fit: the most this well allows is %.2f mm."
         % (rim_r, well_r - TIP_RADIUS - WALL_GAP)),
        (mode != "wall" or wall_z > surface_after,
         "In `wall` the tip sits %.2f mm up, but the well fills to %.2f mm. The tip "
         "would end up in the medium; use `submerged`, or less medium in the well."
         % (wall_z, surface_after)),
        (per_drop >= 0.3,
         "%d release points split a %.1f uL dose into %.2f uL each, which no "
         "pipette here can meter. Use fewer points."
         % (p.drops_per_well, dose_per_well, per_drop)),
        (deliv_load_v >= deliv_min,
         "A %.1f uL dose comes out as %d draw(s) of %.2f uL, under the %.1f uL "
         "floor of the pipette delivering it."
         % (dose_per_well, deliv_loads, deliv_load_v, deliv_min)),
    ]:
        if not ok:
            problems.append(msg)

    # Things worth knowing that are not reasons to stop.
    notes.append(
        "Medium is in the reservoir: you pour %.2f mL into %d channel(s), the run "
        "draws %.2f mL, and %.2f mL per channel is unreachable because the floor "
        "is wide and the tip cannot be aimed under a surface thinner than %.1f mm. "
        "In 1.5 mL tubes the same medium stranded about 40 uL a tube."
        % (medium_load / 1000.0, n_medium, total_medium / 1000.0,
           res_dead / 1000.0, RESERVOIR_MIN_DEPTH))
    if n_with_sirna and P20_MIN <= sirna_draw < 2.0:
        notes.append(
            "siRNA draw is %.1f uL. The P20 will do it, but near its floor it is "
            "at its least accurate, and the error lands on a whole condition at "
            "once. A 1:10 working dilution would make this %.1f uL."
            % (sirna_draw, sirna_draw * 10))
    if mode == "above_rim":
        notes.append(
            "`above_rim` splits the dose into %.1f uL a go, released %.1f mm over "
            "the rim. A pendant drop from this tip is nearer 10-15 uL, so expect "
            "the liquid to stay on the tip. This mode is here to be watched, not "
            "to be used." % (per_drop, ABOVE_RIM_Z))
    if mode == "wall" and not tip_each_well:
        notes.append(
            "`wall` touches the tip to the well wall, %.1f mm above the medium, "
            "and the same tip then returns to the complex tube for the next well. "
            "Nothing crosses between conditions, but plate liquid can reach that "
            "condition's tube. Tip policy `per_well` removes that at %d tips "
            "instead of %d." % (wall_z - surface_before, n_cond * reps, n_cond))
    if mode == "submerged":
        notes.append(
            "`submerged` puts the tip in the cells' medium, so tip policy is "
            "forced to one per well: %d tips." % (n_cond * reps))
    if p.prefill_dest:
        notes.append(
            "Prefill is on: the plate is filled with %d uL a well from the "
            "reservoir, which is what the reservoir is for - %.2f mL is more than "
            "a rack of 1.5 mL tubes could have supplied. That is for a dye run. "
            "On cells it must be off."
            % (p.well_medium_ul, prefill_total / 1000.0))
    elif p.well_medium_ul and mode != "above_rim":
        notes.append(
            "Release height assumes %d uL already in each well. On an empty plate "
            "the liquid is let go %.1f mm above a dry bottom and will run down the "
            "wall." % (p.well_medium_ul, wall_z))
    if delivery_is_20 and deliv_loads > 1:
        trimmed = round(p.medium_ul - (dose_per_well - (P20_MAX - 0.5)) / 2.0 - 0.05, 1)
        notes.append(
            "The %.1f uL dose is over what one P20 load carries, so every well "
            "costs %d aspirations. Medium at %.1f uL an arm would bring the dose "
            "to %.1f uL and halve that, at the cost of no longer being exactly "
            "ten times down."
            % (dose_per_well, deliv_loads, trimmed,
               p.sirna_ul + p.reagent_ul + 2 * trimmed))

    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- What to load -------------------------------------------------------
    say = protocol.comment
    say("=" * 70)
    say("96-WELL TRANSFECTION  |  %d conditions x %d wells = %d wells, %.1f uL each"
        % (n_cond, reps, wells_needed, dose_per_well))
    say("-" * 70)
    say("LOAD, 1.5 mL rack in slot %d:" % SLOT_TUBES)
    say("  %-4s %s" % (REAGENT_TUBE, "neat transfection reagent, %.0f uL (uses %.1f)"
                       % (reagent_load, reagent_neat)))
    for c in CONDITIONS:
        if c["sirna_source"]:
            what = c["name"] if not DYE_RUN else "%s  [dye run: %s]" % (c["name"], c["dye"])
            dil = "" if p.sirna_dilution == 1 else " as a 1:%d working dilution" % p.sirna_dilution
            say("  %-4s %s%s, %.0f uL (uses %.1f)"
                % (c["sirna_source"], what, dil, sirna_load, sirna_draw))
    say("  LEAVE EMPTY: %s" % ", ".join([REAGENT_MIX_TUBE] + cond_names
                                        + ["A1-A6 (medium has moved)"]))
    say("-" * 70)
    say("LOAD, %s in slot %d - MEDIUM ONLY:" % (MEDIUM_RESERVOIR, SLOT_RESERVOIR))
    for ch in medium_used:
        say("  %-4s %s, %.0f uL  (run draws %.0f; %.0f uL unreachable)"
            % (ch, "Opti-MEM" if not DYE_RUN else "buffer", medium_load,
               total_medium / n_medium, res_dead))
    if len(MEDIUM_CHANNELS) > n_medium:
        say("  LEAVE EMPTY: %s" % ", ".join(MEDIUM_CHANNELS[n_medium:]))
    say("-" * 70)
    say("PLATE, slot %d:" % SLOT_DEST)
    for i, c in enumerate(CONDITIONS):
        ws = wells_for(i)
        say("  %-15s -> %s" % (c["name"], ", ".join(w.well_name for w in ws)))
    say("-" * 70)
    say("Per condition: siRNA arm %.1f uL (%.1f siRNA + %.1f medium), reagent arm %.1f uL"
        % (sirna_arm_total, sirna_draw, medium_in_sirna_arm, reagent_arm_total))
    say("Reagent master mix %.1f uL = %.1f neat + %.1f medium, shared by all %d"
        % (reagent_mix_total, reagent_neat, medium_in_reagent_mix, n_cond))
    say("Medium total %.0f uL%s, from %d reservoir channel(s)"
        % (total_medium, " (incl. plate prefill)" if p.prefill_dest else "", n_medium))
    say("Delivery `%s`: %d point(s) of %.1f uL, %s. Tips: %d P20, %d P300."
        % (mode, p.drops_per_well, per_drop,
           "%.2f mm up the well, %.2f mm off centre" % (wall_z, wall_r) if mode == "wall"
           else ("%.1f mm over the rim, %.2f mm off centre" % (ABOVE_RIM_Z, rim_r)
                 if mode == "above_rim" else "%.2f mm up the well, in the medium" % sub_z),
           tips20_needed, tips300_needed))
    for n in notes:
        say("NOTE: %s" % n)
    say("NOTE: the P300 multi cannot reach a tube rack and cannot meter %.1f uL, so "
        "the two single channels do the whole run. Column-wise delivery would need "
        "the complexes in a plate or trough first." % per_drop)
    if DRY_RUN:
        say("DRY RUN: tips returned, delays skipped")
    say("=" * 70)

    # ---- Helpers ------------------------------------------------------------
    tipped = {}

    def ensure_tip(pip):
        if pip.mount not in tipped:
            pip.pick_up_tip()
            tipped[pip.mount] = pip

    def done(pip):
        pip.return_tip() if DRY_RUN else pip.drop_tip()

    def drop_all():
        for pip in list(tipped.values()):
            done(pip)
        tipped.clear()

    def pause(seconds):
        if not DRY_RUN:
            protocol.delay(seconds=seconds)

    def wait(minutes, why):
        if DRY_RUN:
            say("DRY RUN: skipping %d min (%s)" % (minutes, why))
        else:
            say("Waiting %d min: %s" % (minutes, why))
            protocol.delay(minutes=minutes)

    def pipette_for(volume):
        """20 uL sits at the P300's floor, its least accurate point, and at the
        P20's ceiling, its most accurate. Choose per volume, not per phase."""
        return p20 if volume <= P20_MAX else p300

    def tube_z(ul):
        """Where to aim, given what we believe the tube will hold at that
        moment: just under the surface, so the outside of the tip stays as dry
        as it can and the film it carries stays a film."""
        if ul <= 0:
            return MIN_Z
        if ul <= EP_CONE_UL:
            surface = EP_CONE_MM * (ul / EP_CONE_UL) ** (1.0 / 3.0)
        else:
            surface = EP_CONE_MM + (ul - EP_CONE_UL) / EP_BARREL_UL_PER_MM
        return max(MIN_Z, surface - SUBMERGE)

    def draw(pip, name, volume, rate=SLOW):
        after = level[name] - volume
        if after < -0.05:
            raise RuntimeError("Tube %s: asked for %.1f uL, %.1f uL believed left."
                               % (name, volume, level[name]))
        pip.aspirate(volume, tubes[name].bottom(tube_z(after)), rate=rate)
        level[name] = after

    def put(pip, name, volume, rate=SLOW):
        """Laid in under the surface the liquid will have afterwards. Dropped
        through air a surfactant foams, and foam interferes with complexes."""
        after = level[name] + volume
        pip.dispense(volume, tubes[name].bottom(tube_z(after)), rate=rate, push_out=0)
        level[name] = after

    def res_z(ul):
        """The reservoir's own height model, and the only one in the file that
        is not a Safe-Lock cone: a flat floor, so the surface is volume over
        area. Used by medium_into and nothing else."""
        if ul <= 0:
            return MIN_Z
        return max(MIN_Z, ul / res_area - SUBMERGE)

    def medium_into(target, volume, into_tube=None):
        """Dispensed from above, so the tip never touches the destination.
        That is what lets one tip serve every medium transfer in the run.
        Aspirates from the reservoir, so it keeps its own level book and its
        own height model rather than going through draw()."""
        left = volume
        while left > 0.1:
            pip = pipette_for(left)
            ensure_tip(pip)
            # In channel order, each drained to its floor before the next is
            # touched, so which channel empties when is predictable.
            ch = next((c for c in medium_used
                       if res_level[c] - res_dead > 0.1), None)
            if ch is None:
                raise RuntimeError(
                    "Reservoir is down to its %.2f mL floor with %.1f uL still to "
                    "dispense. Pour more, or add a channel to MEDIUM_CHANNELS."
                    % (res_dead / 1000.0, left))
            this = min(left, pip.max_volume, res_level[ch] - res_dead)
            after = res_level[ch] - this
            pip.aspirate(this, reservoir[ch].bottom(res_z(after)), rate=1.0)
            res_level[ch] = after
            pip.dispense(this, target.top(-1), rate=1.0)
            pip.blow_out(target.top(-1))
            if into_tube:
                level[into_tube] += this
            left -= this

    def take_reagent(pip, volume):
        """Pre-wet so the film on the tip wall is already there when the real
        volume is measured, pause while liquid finishes climbing the tip, then
        touch off the drop clinging to the outside."""
        z = tube_z(level[REAGENT_TUBE] - volume)
        pip.aspirate(volume, tubes[REAGENT_TUBE].bottom(z), rate=SLOW)
        pip.dispense(volume, tubes[REAGENT_TUBE].bottom(z + 1.0), rate=SLOW)
        pip.aspirate(volume, tubes[REAGENT_TUBE].bottom(z), rate=SLOW)
        pause(1)
        pip.touch_tip(tubes[REAGENT_TUBE], v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        level[REAGENT_TUBE] -= volume

    def gentle_mix(pip, name, reps_=MIX_REPS):
        """Complexes shear apart if stirred hard, and blowing air through a
        surfactant makes foam. Hence the slow rate, few strokes, push_out=0."""
        volume = min(level[name] * 0.5, pip.max_volume * 0.8)
        if volume < 1.0:
            return
        for _ in range(reps_):
            pip.aspirate(volume, tubes[name].bottom(MIN_Z), rate=GENTLE)
            pip.dispense(volume, tubes[name].bottom(tube_z(level[name])), rate=GENTLE,
                         push_out=0)

    def release_points(well):
        """Where the dose is let go. In `wall` the tip is inside the well,
        against the wall and just above the medium, and the dose is spread
        around the circumference so it enters at several points rather than
        landing on the cells in one stream."""
        if mode == "above_rim":
            base, r, n = well.top(ABOVE_RIM_Z), rim_r, p.drops_per_well
        elif mode == "submerged":
            base, r, n = well.bottom(sub_z), wall_r, 1
        else:
            base, r, n = well.bottom(wall_z), wall_r, p.drops_per_well
        pts = []
        for i in range(n):
            a = 2.0 * math.pi * i / n
            pts.append(base.move(types.Point(x=r * math.cos(a), y=r * math.sin(a))))
        return pts

    def deliver(pip, name, well):
        """The dose is bigger than the P20 holds, so the release points are
        grouped into as few loads as will carry them - and into loads of equal
        size, because a 17 uL draw followed by a 3.4 uL one measures the same
        well with two different parts of the pipette's range."""
        pts = release_points(well)
        each = dose_per_well / len(pts)
        cap = pip.max_volume - 0.5

        items = []
        for pt in pts:
            k = max(1, int(math.ceil(each / cap)))      # equal parts, not cap + crumb
            for _ in range(k):
                items.append((pt, each / k))
        target = dose_per_well / max(1, int(math.ceil(dose_per_well / cap)))

        load, load_v = [], 0.0
        for pt, v in items + [(None, 0.0)]:
            if load and (pt is None or load_v + v > cap or load_v >= target - 1e-6):
                draw(pip, name, round(load_v, 2), rate=SLOW)
                pause(0.5)
                for q, qv in load:
                    pip.dispense(qv, q, rate=GENTLE, push_out=0)
                    pause(0.3)
                if mode != "above_rim":
                    # Shed whatever is still hanging on the tip onto the wall,
                    # where it runs down into the medium.
                    pip.touch_tip(well, v_offset=touch_z - well_depth,
                                  radius=0.85, speed=TOUCH_SPEED)
                load, load_v = [], 0.0
            if pt is not None:
                load.append((pt, v))
                load_v += v

    # =========================================================================
    # 1. Medium everywhere it is needed. One tip per pipette: it is clean, it
    #    dispenses from above, and it touches nothing.
    # =========================================================================
    say(">> 1. Medium, from reservoir channel(s) %s" % ", ".join(medium_used))
    if p.prefill_dest:
        say("   prefilling %d wells with %d uL (dye run; no cells here)"
            % (wells_needed, p.well_medium_ul))
        for i in range(n_cond):
            for well in wells_for(i):
                medium_into(well, float(p.well_medium_ul))
    for cond, name in zip(CONDITIONS, cond_names):
        # A reagent-only control gets medium in place of its siRNA, so the arm
        # volume and the lipid dose match every other condition.
        volume = sirna_arm_total if cond["sirna_source"] is None else medium_in_sirna_arm
        medium_into(tubes[name], volume, into_tube=name)
    medium_into(tubes[REAGENT_MIX_TUBE], medium_in_reagent_mix,
                into_tube=REAGENT_MIX_TUBE)
    drop_all()

    # =========================================================================
    # 2. siRNA, one condition at a time, fresh tips each time.
    #    Fewer tips would score better, but a trace of the wrong siRNA makes
    #    that condition's knockdown data meaningless. This is where to spend.
    # =========================================================================
    say(">> 2. siRNA, %.1f uL per condition" % sirna_draw)
    for cond, name in zip(CONDITIONS, cond_names):
        src = cond["sirna_source"]
        if src is None:
            continue
        pip = pipette_for(sirna_draw)
        pip.pick_up_tip()
        draw(pip, src, sirna_draw, rate=0.5)
        pause(1)
        # Shed the film on the outside before it rides into the arm: at this
        # scale that drop is a measurable part of the dose.
        pip.touch_tip(tubes[src], v_offset=-2, radius=0.8, speed=TOUCH_SPEED)
        put(pip, name, sirna_draw, rate=0.5)
        # A small volume into a much larger one: rinse the tip so none is left.
        pip.mix(2, min(pip.max_volume * 0.8, level[name] * 0.4),
                tubes[name].bottom(MIN_Z), rate=0.5)
        pip.blow_out(tubes[name].top(-2))
        done(pip)

    # =========================================================================
    # 3. One reagent master mix for the whole run, then let it stand.
    # =========================================================================
    say(">> 3. Reagent master mix: %.1f uL neat into %.1f uL medium"
        % (reagent_neat, medium_in_reagent_mix))
    pip = pipette_for(reagent_neat)
    pip.pick_up_tip()
    left = reagent_neat
    while left > 0.05:
        this = min(left, pip.max_volume)
        take_reagent(pip, this)
        put(pip, REAGENT_MIX_TUBE, this, rate=SLOW)
        left -= this
    done(pip)

    p300.pick_up_tip()
    gentle_mix(p300, REAGENT_MIX_TUBE)
    done(p300)
    wait(p.stand_min, "reagent dilution standing")

    # =========================================================================
    # 4. Combine. Every condition in one pass, then a single incubation, so
    #    all of them wait exactly the same time.
    # =========================================================================
    say(">> 4. Combining, %.1f uL of master mix per condition" % reagent_arm_total)
    for cond, name in zip(CONDITIONS, cond_names):
        # One tip per condition. The mix is shared, but the tip enters each
        # condition tube, so reusing it would carry siRNA back into the mix.
        pip = pipette_for(min(reagent_arm_total, P300_MAX))
        pip.pick_up_tip()
        left = reagent_arm_total
        while left > 0.1:
            this = min(left, pip.max_volume)
            draw(pip, REAGENT_MIX_TUBE, this, rate=SLOW)
            pause(1)
            put(pip, name, this, rate=SLOW)
            left -= this
        gentle_mix(pip, name)
        done(pip)

    wait(p.incubation_min, "complex formation, identical for all conditions")

    # =========================================================================
    # 5. Onto the cells.
    # =========================================================================
    say(">> 5. Delivering %.1f uL per well, %d release point(s), mode `%s`"
        % (dose_per_well, p.drops_per_well, mode))
    for i, (cond, name) in enumerate(zip(CONDITIONS, cond_names)):
        pip = p20 if delivery_is_20 else p300
        if not tip_each_well:
            pip.pick_up_tip()
        for well in wells_for(i):
            if tip_each_well:
                pip.pick_up_tip()
            deliver(pip, name, well)
            if tip_each_well:
                done(pip)
        if not tip_each_well:
            done(pip)

    say("Done: %d wells, %.1f uL each." % (wells_needed, dose_per_well))


# =============================================================================
# OPEN QUESTIONS this run is meant to settle, for the client meeting
# =============================================================================
# 1. Delivery. At 96-well the dose is too small to fall as drops. Is the tip
#    against the dry upper wall acceptable, or must nothing enter the well?
# 2. Tips. `per_condition` is 4 tips a plate, `per_well` is one per well. Which
#    side of that does the lab want to be on?
# 3. siRNA. The draw is ~1.5 uL per condition at 6 replicates. Does she want to
#    supply a 1:10 working dilution, or should the robot make it on deck?
# 4. Medium on the cells. 100 uL per well assumed, which sets the release
#    height. Confirm, and confirm whether the medium is changed before adding.
# 5. Plate map. One condition per column. Does that suit her readout?
# 6. Replicates. Six fills a column and leaves 8 columns free. What does she
#    actually run, and does she want a no-treatment column?

"""
Dilutes nucleic acid and transfection reagent separately, combines them so
complexes form, and delivers the result dropwise to a plate of cells.

Both arms are prepared for EVERY condition before any are combined, so each
condition waits the same incubation. Prepared one at a time, the first would
reach the cells after 20 min and the last much later, and complex age affects
efficiency - a scheduling artefact that looks like a biological result.

Volumes are entered in the Opentrons App before the run, not in this file.
The defaults are the client's own 12-well numbers. Nobody edits Python to
change an experiment.

Dye test: load dye in place of siRNA, buffer everywhere else, and run it
unchanged. Same movements, same volumes, same timings.

Not automated: cell plating, the 16 h medium change, the 24-96 h incubation.
"""

import math
from opentrons import protocol_api, types

metadata = {
    "apiLevel": "2.19",
    "protocolName": "Transfection complex preparation and delivery",
    "author": "Team X, MRes SSB 2026",
}

# =============================================================================
# RUN SETUP - the team sets this before the run; the client never sees it
# =============================================================================

DRY_RUN = False     # tips returned to the rack, delays skipped
CONFIRMED = False   # set True once the deck and labware are checked on the robot

# One entry per condition. sirna_source is a tube in the 1.5 mL rack, or None
# for a reagent-only control, which gets medium in place of siRNA so the lipid
# dose stays identical to every other well.
CONDITIONS = [
    {"name": "siRNA-TF1",     "sirna_source": "B1"},
    {"name": "siRNA-TF2",     "sirna_source": "B2"},
    {"name": "non-targeting", "sirna_source": "B3"},
    {"name": "reagent-only",  "sirna_source": None},
]

# Destination plate. The volumes below are the client's 12-well numbers, so
# the default plate is 12-well. Change both together, never one alone.
DEST_PLATE = "corning_12_wellplate_6.9ml_flat"
TUBE_RACK = "opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap"
MEDIUM_RACK = "opentrons_15_tuberack_nest_15ml_conical"
TIPS_300, TIPS_20 = "opentrons_96_tiprack_300ul", "opentrons_96_tiprack_20ul"

SLOTS = {"dest": 1, "tips300": 2, "tips20": 3, "tubes": 4, "medium": 5}
P300, P300_MOUNT = "p300_single_gen2", "left"
P20, P20_MOUNT = "p20_single_gen2", "right"

REAGENT_TUBE = "D1"                                   # neat reagent, you load
REAGENT_MIX_TUBE = "D2"                               # protocol fills
COMPLEX_TUBES = ["C1", "C2", "C3", "C4", "C5", "C6"]  # protocol fills
MEDIUM_TUBES = ["A1", "A2", "A3"]                     # 15 mL rack, you load

EXCESS = 1.10        # spare master mix so the last well is not short
DROPS_PER_WELL = 6   # dispense positions spread around each well

# Fixed handling. The reagent is a cationic lipid: a surfactant that wets the
# tip wall, foams when pushed hard, and leaves a film. These are deliberately
# gentler than the settings used for a dye dilution series.
SLOW, GENTLE = 0.4, 0.3
MIX_REPS = 3
TOUCH_SPEED = 20     # mm/s; the 60 default flicks liquid off the tip
ASPIRATE_Z = 1.5     # mm above the tube bottom
DROP_Z = 2.0         # mm above the destination rim, so the tip never touches
DROP_RADIUS = 0.35   # fraction of the well radius; checked against the tip below
TIP_RADIUS, WALL_GAP = 0.75, 0.5   # mm, for the drop-position fit check

P20_MIN, P20_MAX = 1.0, 20.0
P300_MIN, P300_MAX = 20.0, 300.0
TUBE_MAX = 1500.0
MEDIUM_DEAD = 500.0


def add_parameters(parameters):
    """The pre-run form in the Opentrons App. Defaults are the client's own
    12-well protocol, so an unchanged run reproduces what she does by hand."""
    parameters.add_int(
        variable_name="sirna_ul", display_name="siRNA per well (uL)",
        description="Volume of siRNA stock per destination well",
        default=2, minimum=1, maximum=20, unit="uL")
    parameters.add_int(
        variable_name="reagent_ul", display_name="Reagent per well (uL)",
        description="Volume of neat reagent per destination well",
        default=2, minimum=1, maximum=20, unit="uL")
    parameters.add_int(
        variable_name="medium_ul", display_name="Medium per arm per well (uL)",
        description="Opti-MEM in EACH arm, per destination well",
        default=100, minimum=20, maximum=300, unit="uL")
    parameters.add_int(
        variable_name="replicates", display_name="Replicate wells per condition",
        description="How many destination wells each condition fills",
        default=2, minimum=1, maximum=12)
    parameters.add_int(
        variable_name="stand_min", display_name="Reagent stand time (min)",
        description="How long the diluted reagent stands before combining",
        default=5, minimum=0, maximum=30, unit="min")
    parameters.add_int(
        variable_name="incubation_min", display_name="Complex incubation (min)",
        description="Complex formation time, identical for every condition",
        default=20, minimum=1, maximum=60, unit="min")


def run(protocol: protocol_api.ProtocolContext):
    if not CONFIRMED and not protocol.is_simulating():
        raise RuntimeError("CONFIRMED is False: check the deck and labware first.")

    p = protocol.params
    n_cond = len(CONDITIONS)
    reps = p.replicates

    # ---- Volumes, all derived from the form. No number is hard-coded. -------
    # Each arm carries its own additive plus medium.
    sirna_arm_per_well = p.sirna_ul + p.medium_ul
    reagent_arm_per_well = p.reagent_ul + p.medium_ul
    dose_per_well = sirna_arm_per_well + reagent_arm_per_well

    # Per condition, with spare.
    sirna_per_cond = round(p.sirna_ul * reps * EXCESS, 1)
    medium_in_sirna_arm = round(p.medium_ul * reps * EXCESS, 1)
    reagent_draw_per_cond = round(reagent_arm_per_well * reps * EXCESS, 1)

    # One reagent master mix for every condition. The second EXCESS is not a
    # duplicate: the first covers the wells each draw must fill, the second
    # leaves something in the tube so the final draw is not scraping it dry.
    reagent_mix_total = round(reagent_draw_per_cond * n_cond * EXCESS, 1)
    reagent_neat = round(p.reagent_ul * reps * n_cond * EXCESS * EXCESS, 1)
    medium_in_reagent_mix = round(reagent_mix_total - reagent_neat, 1)
    total_medium = medium_in_sirna_arm * n_cond + medium_in_reagent_mix

    # Load enough medium that the surface sits well clear of the conical's
    # cone, where a height estimate is unreliable.
    medium_load = max(5000.0, total_medium * 1.5 / len(MEDIUM_TUBES) + MEDIUM_DEAD)

    # ---- Deck ---------------------------------------------------------------
    dest = protocol.load_labware(DEST_PLATE, SLOTS["dest"])
    tubes = protocol.load_labware(TUBE_RACK, SLOTS["tubes"])
    med_rack = protocol.load_labware(MEDIUM_RACK, SLOTS["medium"])
    racks300 = [protocol.load_labware(TIPS_300, SLOTS["tips300"])]
    racks20 = [protocol.load_labware(TIPS_20, SLOTS["tips20"])]
    p300 = protocol.load_instrument(P300, P300_MOUNT, tip_racks=racks300)
    p20 = protocol.load_instrument(P20, P20_MOUNT, tip_racks=racks20)

    reagent = tubes[REAGENT_TUBE]
    reagent_mix = tubes[REAGENT_MIX_TUBE]
    cond_tubes = [tubes[t] for t in COMPLEX_TUBES[:n_cond]]
    medium_left = {t: medium_load for t in MEDIUM_TUBES}

    # ---- Geometry, read from the labware rather than assumed ----------------
    dw = dest["A1"]
    well_r = (dw.diameter / 2.0) if getattr(dw, "diameter", None) \
        else min(dw.length, dw.width) / 2.0
    drop_r = DROP_RADIUS * well_r
    max_drop_r = well_r - TIP_RADIUS - WALL_GAP

    # ---- Preflight. Fail now, not halfway through a plate of cells. ---------
    tips20_needed = sum(1 for c in CONDITIONS if c["sirna_source"]) + 1 + n_cond
    tips300_needed = 3 + n_cond
    wells_needed = n_cond * reps
    complex_per_cond = round(dose_per_well * reps * EXCESS, 1)
    medium_usable = len(MEDIUM_TUBES) * (medium_load - MEDIUM_DEAD)
    positions = [REAGENT_TUBE, REAGENT_MIX_TUBE] + COMPLEX_TUBES[:n_cond] \
        + [c["sirna_source"] for c in CONDITIONS if c["sirna_source"]]

    problems = []
    for ok, msg in [
        (wells_needed <= len(dest.wells()),
         "Need %d wells, %s has %d. Reduce replicates or conditions."
         % (wells_needed, DEST_PLATE, len(dest.wells()))),
        (n_cond <= len(COMPLEX_TUBES),
         "%d conditions but only %d tubes listed in COMPLEX_TUBES." % (n_cond, len(COMPLEX_TUBES))),
        (len(positions) == len(set(positions)),
         "A tube position is assigned to more than one thing: %s"
         % ", ".join(sorted({x for x in positions if positions.count(x) > 1}))),
        (sirna_per_cond >= P20_MIN,
         "siRNA volume per condition is %.2f uL, under the P20 minimum of %.1f. "
         "Raise replicates, or dilute the stock so a larger volume carries the "
         "same amount." % (sirna_per_cond, P20_MIN)),
        (reagent_neat >= P20_MIN,
         "Reagent volume is %.2f uL, under the P20 minimum of %.1f. Prepare an "
         "intermediate dilution first." % (reagent_neat, P20_MIN)),
        (complex_per_cond <= TUBE_MAX,
         "Complex per condition is %.0f uL, over the %.0f uL tube."
         % (complex_per_cond, TUBE_MAX)),
        (reagent_mix_total <= TUBE_MAX,
         "Reagent master mix is %.0f uL, over the %.0f uL tube. Split it or run "
         "fewer conditions." % (reagent_mix_total, TUBE_MAX)),
        (dose_per_well <= dw.max_volume,
         "Dose of %.0f uL does not fit a %.0f uL well." % (dose_per_well, dw.max_volume)),
        (total_medium <= medium_usable,
         "Need %.0f uL of medium, only %.0f uL reachable. Add tube positions."
         % (total_medium, medium_usable)),
        (tips20_needed <= 96 * len(racks20), "Need %d P20 tips." % tips20_needed),
        (tips300_needed <= 96 * len(racks300), "Need %d P300 tips." % tips300_needed),
        (drop_r <= max_drop_r,
         "Drop radius %.2f mm will not fit: the most this well allows is %.2f mm."
         % (drop_r, max_drop_r)),
        (P300_MIN <= medium_in_sirna_arm <= P300_MAX * 4,
         "Medium per condition is %.1f uL, under the P300 minimum of %.0f."
         % (medium_in_sirna_arm, P300_MIN)),
    ]:
        if not ok:
            problems.append(msg)
    if problems:
        raise RuntimeError("Configuration problems:\n  - " + "\n  - ".join(problems))

    # ---- What to load -------------------------------------------------------
    say = protocol.comment
    say("=" * 64)
    say("Load: %s of 15 mL rack, %.1f mL medium each"
        % (", ".join(MEDIUM_TUBES), medium_load / 1000.0))
    say("      %s of 1.5 mL rack, neat reagent (needs %.1f uL)"
        % (REAGENT_TUBE, reagent_neat))
    for c in CONDITIONS:
        if c["sirna_source"]:
            say("      %s of 1.5 mL rack, %s (needs %.1f uL)"
                % (c["sirna_source"], c["name"], sirna_per_cond))
    say("Leave empty: %s"
        % ", ".join([REAGENT_MIX_TUBE] + COMPLEX_TUBES[:n_cond]))
    say("-" * 64)
    say("%d conditions x %d wells = %d wells, %.0f uL each"
        % (n_cond, reps, wells_needed, dose_per_well))
    for i, c in enumerate(CONDITIONS):
        wells = dest.wells()[i * reps:(i + 1) * reps]
        say("  %-15s -> %s" % (c["name"], ", ".join(w.well_name for w in wells)))
    say("Medium needed %.0f uL; drops %.2f mm from centre (limit %.2f)"
        % (total_medium, drop_r, max_drop_r))
    if DRY_RUN:
        say("DRY RUN: tips returned, delays skipped")
    say("=" * 64)

    # ---- Helpers ------------------------------------------------------------
    def done(pip):
        pip.return_tip() if DRY_RUN else pip.drop_tip()

    def wait(minutes, why):
        if DRY_RUN:
            say("DRY RUN: skipping %d min (%s)" % (minutes, why))
        else:
            say("Waiting %d min: %s" % (minutes, why))
            protocol.delay(minutes=minutes)

    def medium_depth(tube_name):
        """Depth to aim for in a 15 mL conical, from how much we believe is
        left. The cone holds roughly the first 1.2 mL in its own 22 mm, so
        that volume is subtracted before the straight-sided part is counted.
        Approximate by design: the OT-2 cannot see liquid."""
        ul = medium_left[tube_name]
        if ul <= 1200.0:
            surface = 22.0 * (ul / 1200.0) ** (1.0 / 3.0)
        else:
            surface = 22.0 + (ul - 1200.0) / 174.0
        return max(3.0, surface - 5.0)

    def take_medium(pip, volume):
        for name in MEDIUM_TUBES:
            if medium_left[name] - volume > MEDIUM_DEAD:
                pip.aspirate(volume, med_rack[name].bottom(medium_depth(name)))
                medium_left[name] -= volume
                return
        raise RuntimeError("Ran out of reachable medium mid-run.")

    def move_medium(volume, target):
        """Dispensed from above, so the tip never touches the destination.
        That is what lets one tip serve every medium transfer."""
        left = volume
        while left > 0.5:
            this = min(left, P300_MAX)
            take_medium(p300, this)
            p300.dispense(this, target.top(-2))
            p300.blow_out(target.top(-2))
            left -= this

    def take_reagent(pip, volume):
        """Pre-wet so the film on the tip wall is already there when the real
        volume is measured, pause while liquid finishes climbing, then touch
        off the drop clinging to the outside."""
        pip.aspirate(volume, reagent.bottom(1.0), rate=SLOW)
        pip.dispense(volume, reagent.bottom(3.0), rate=SLOW)
        pip.aspirate(volume, reagent.bottom(1.0), rate=SLOW)
        protocol.delay(seconds=1)
        pip.touch_tip(reagent, v_offset=-2, radius=0.8, speed=TOUCH_SPEED)

    def gentle_mix(pip, volume, well, reps_=MIX_REPS):
        """Complexes shear apart if stirred hard, and blowing air through a
        surfactant makes foam that interferes with complex formation. Hence
        the slow rate, few strokes, and push_out=0."""
        volume = min(volume, pip.max_volume * 0.8)
        for _ in range(reps_):
            pip.aspirate(volume, well.bottom(1.0), rate=GENTLE)
            pip.dispense(volume, well.bottom(4.0), rate=GENTLE, push_out=0)

    def deliver_dropwise(pip, volume, well):
        """The OT-2 dispenses a stream, not drops, so this approximates adding
        dropwise by hand: the dose is split between positions on a circle and
        released above the rim, so nothing touches the cells. Dispensing once
        from above and shaking the plate would be the alternative, but that
        needs a Heater-Shaker and the Biofoundry robots have none."""
        each = volume / DROPS_PER_WELL
        for i in range(DROPS_PER_WELL):
            a = 2.0 * math.pi * i / DROPS_PER_WELL
            target = well.top(DROP_Z).move(
                types.Point(x=drop_r * math.cos(a), y=drop_r * math.sin(a)))
            pip.dispense(each, target, rate=GENTLE, push_out=0)
            if not DRY_RUN:
                protocol.delay(seconds=0.3)

    def pipette_for(volume):
        """20 uL sits at the P300's floor, its least accurate point, and at the
        P20's ceiling, its most accurate. Choose per volume, not per phase."""
        return p20 if volume <= P20_MAX else p300

    # =========================================================================
    # 1. Medium into every tube. One tip: it is clean and touches nothing.
    # =========================================================================
    say(">> 1. Medium")
    p300.pick_up_tip()
    for cond, tube in zip(CONDITIONS, cond_tubes):
        # A reagent-only control gets medium in place of its siRNA, so the
        # arm volume and the lipid dose match every other condition.
        extra = sirna_per_cond if cond["sirna_source"] is None else 0.0
        move_medium(medium_in_sirna_arm + extra, tube)
    move_medium(medium_in_reagent_mix, reagent_mix)
    done(p300)

    # =========================================================================
    # 2. siRNA, one condition at a time, fresh tips each time.
    #    Fewer tips would score better, but a trace of the wrong siRNA makes
    #    that condition's knockdown data meaningless. This is where to spend.
    # =========================================================================
    say(">> 2. siRNA, %.1f uL per condition" % sirna_per_cond)
    for cond, tube in zip(CONDITIONS, cond_tubes):
        if cond["sirna_source"] is None:
            continue
        pip = pipette_for(sirna_per_cond)
        pip.pick_up_tip()
        pip.aspirate(sirna_per_cond, tubes[cond["sirna_source"]].bottom(1.0), rate=0.5)
        protocol.delay(seconds=1)
        pip.dispense(sirna_per_cond, tube.bottom(2.0), rate=0.5)
        # A small volume into a much larger one: rinse the tip so none is left.
        pip.mix(2, min(pip.max_volume * 0.8, medium_in_sirna_arm * 0.5),
                tube.bottom(2.0), rate=0.5)
        pip.blow_out(tube.top(-2))
        done(pip)

    # =========================================================================
    # 3. One reagent master mix for the whole run, then let it stand.
    # =========================================================================
    say(">> 3. Reagent master mix: %.1f uL into %.0f uL"
        % (reagent_neat, medium_in_reagent_mix))
    p20.pick_up_tip()
    left = reagent_neat
    while left > 0.05:
        this = min(left, P20_MAX)
        take_reagent(p20, this)
        # Below the surface and slow: dropped from height a surfactant foams.
        p20.dispense(this, reagent_mix.bottom(2.0), rate=SLOW, push_out=0)
        left -= this
    done(p20)

    p300.pick_up_tip()
    gentle_mix(p300, reagent_mix_total * 0.5, reagent_mix)
    done(p300)
    wait(p.stand_min, "reagent dilution standing")

    # =========================================================================
    # 4. Combine. Every condition in one pass, then a single incubation, so
    #    all of them wait exactly the same time.
    # =========================================================================
    say(">> 4. Combining, %.0f uL per condition" % reagent_draw_per_cond)
    for cond, tube in zip(CONDITIONS, cond_tubes):
        # One tip per condition. The mix is shared, but the tip enters each
        # condition tube, so reusing it would carry siRNA back into the mix.
        p300.pick_up_tip()
        left = reagent_draw_per_cond
        while left > 0.5:
            this = min(left, P300_MAX)
            p300.aspirate(this, reagent_mix.bottom(ASPIRATE_Z), rate=SLOW)
            protocol.delay(seconds=1)
            p300.dispense(this, tube.bottom(2.0), rate=SLOW, push_out=0)
            left -= this
        gentle_mix(p300, complex_per_cond * 0.4, tube)
        done(p300)

    wait(p.incubation_min, "complex formation, identical for all conditions")

    # =========================================================================
    # 5. Dropwise onto the cells.
    # =========================================================================
    say(">> 5. Delivering %.0f uL per well in %d drops" % (dose_per_well, DROPS_PER_WELL))
    for i, (cond, tube) in enumerate(zip(CONDITIONS, cond_tubes)):
        wells = dest.wells()[i * reps:(i + 1) * reps]
        # One tip per condition, reused across its own replicate wells: safe
        # because the tip is released above the rim and never enters a well.
        pip = pipette_for(dose_per_well / DROPS_PER_WELL)
        pip.pick_up_tip()
        for well in wells:
            left = dose_per_well
            while left > 0.5:
                this = min(left, pip.max_volume)
                pip.aspirate(this, tube.bottom(1.0), rate=SLOW)
                protocol.delay(seconds=0.5)
                deliver_dropwise(pip, this, well)
                left -= this
        done(pip)

    say("Done: %d wells." % wells_needed)

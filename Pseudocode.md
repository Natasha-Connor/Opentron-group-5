#  Pseudocode - Genetic manipulation of cells in high-throughput  
Code -
Code -
## Code B - Forward-Dye Delivery Test
**Purpose**

Compare fluorescein delivery across four 20 µL transfers using fresh or reused tips at 5 and 6 mm above the receiving well floor. Run tip-contact at 3 mm for positive controls.

**Inputs**

- `RUNS` and `CONTROL_RUNS`, which define each run’s source well, four receiving wells in dispense order, dispense height, and tip policy.
- A reservoir with fluorescein in A1 and clear buffer in A7.
- Two 96-well plates, a P300 for plate preparation, and a P20 for fluorescein transfers.

**Outputs**

- A receiving plate with 72 assay wells, each receiving 100 µL buffer and a 20 µL fluorescein transfer.
- Four buffer-only blanks in E9–E12, each containing 120 µL buffer.
- Eight reserved reference wells in F9–F12 and G9–G12 for manual preparation with 100 µL buffer and 20 µL fluorescein.

**Pseudocode**

```text
BEGIN run(protocol):

  LOAD receiving plate in slot 1 and source plate in slot 2
  LOAD P20 tip rack in slot 3, reservoir in slot 5, and P300 tip rack in slot 6
  LOAD P300 on the left mount and P20 on the right mount

  VALIDATE the plate layout:
      CHECK that runs are numbered 1–18 in order
      CHECK that each run has a unique source well and four receiving wells
      CHECK for 72 assay wells, 4 blanks, and 8 reserved reference wells
      CHECK for duplicate receiving-well assignments or overlaps with reference wells
      CHECK for three runs per height and tip-policy combination
      STOP if any check fails

  PICK UP one P300 tip for buffer
  FOR each assay well and blank:
      SET volume to 100 µL for assay wells or 120 µL for blanks
      ASPIRATE buffer from reservoir A7 at 2 mm above the floor
          at 0.5 × the default aspiration rate
      DISPENSE 4 mm below the receiving-well rim
      BLOW OUT at the same position
  DISCARD tip

  PICK UP a new P300 tip for fluorescein
  FOR each of the 18 source wells:
      ASPIRATE 200 µL fluorescein from reservoir A1 at 2 mm above the floor
      DISPENSE 4 mm below the source-well rim
      BLOW OUT at the same position
  DISCARD tip

  EXECUTE main runs 1–12 at their assigned heights of 5 or 6 mm
  EXECUTE tip-contact control runs 13–18 at 3 mm

END


PROCEDURE execute_runs(run_list):

  FOR each run in run_list:
      LOG run ID, source well, receiving wells, dispense height, and tip policy

      IF tip policy is Reuse:
          PICK UP one P20 tip for the run

      FOR each of the four receiving wells in order:
          IF tip policy is Fresh:
              PICK UP a new P20 tip

          ASPIRATE 20 µL from the run’s fluorescein source well
              at 1 mm above the floor and 0.4 × the default aspiration rate
          TOUCH TIP in the source well using offset −2 mm, radius 0.8, and speed 20 mm/s
          DISPENSE at the assigned height above the receiving-well floor
              at 0.5 × the default dispense rate
          BLOW OUT at the same position

          IF tip policy is Fresh:
              DISCARD tip after this transfer

      IF tip policy is Reuse:
          DISCARD tip after the fourth transfer

END PROCEDURE
```
## Code A - Reverse-Dye Carryback Test

**Purpose**

Test if fluorescein is carried back into a clear buffer source well during four 20 µL transfers. Compare fresh and reused P20 tips at dispense heights of 5 and 6 mm, with tip-contact positive controls at 3 mm.

**Inputs**

- `RUNS`, which defines 16 main runs with four replicates per height and tip-policy combination.
- `POSITIVE_CONTROLS`, which defines eight runs at 3 mm with four replicates per tip policy.
- A reservoir with fluorescein in A1 and clear buffer in A7.
- Two 96-well plates, a P300 for plate preparation, and a P20 for the transfers.

**Outputs**

- A source plate with 24 buffer wells for carryback measurement and 2 buffer only blanks in A4 and B4.
- A receiving plate with 96 wells, each prefilled with 100 µL fluorescein and assigned one 20 µL buffer transfer.

**Pseudocode**

```text
BEGIN run(protocol):

  LOAD receiving plate in slot 1 and source plate in slot 2
  LOAD P20 tip rack in slot 3, reservoir in slot 5, and P300 tip rack in slot 6
  LOAD P300 on the left mount and P20 on the right mount

  CHECK that each well within each plate or reservoir has distinct XY coordinates
      after rounding to 0.1 mm
  STOP if any coordinates are duplicated within a labware item

  PICK UP one P300 tip for buffer
  FOR each of the 24 run source wells and the two blanks:
      SET fill volume to 200 µL for a run source well or 120 µL for a blank
      ASPIRATE buffer from reservoir A7 at 2 mm above the reservoir floor
      DISPENSE into the source plate at 4 mm below the well rim
      BLOW OUT at the same position
  DISCARD tip

  PICK UP a new P300 tip for fluorescein
  FOR each of the 96 receiving wells:
      ASPIRATE 100 µL fluorescein from reservoir A1
          at 2 mm above the reservoir floor
      DISPENSE into the receiving plate at 4 mm below the well rim
      BLOW OUT at the same position
  DISCARD tip

  EXECUTE main runs 1–16 at their assigned heights of 5 or 6 mm
  EXECUTE positive-control runs 17–24 at 3 mm

END


PROCEDURE execute_runs(run_list):

  FOR each run in run_list:
      IF tip policy is Reuse:
          PICK UP one P20 tip for all four transfers

      FOR each of the four receiving wells in the listed order:
          IF tip policy is Fresh:
              PICK UP a new P20 tip

          ASPIRATE 20 µL from the same buffer source well for this run
              at 1 mm above the source-well floor
              and 0.4 × the default aspiration rate
          TOUCH TIP in the source well using offset −2 mm, radius 0.8, and speed 20 mm/s
          DISPENSE into the fluorescein receiving well at the assigned height
              above the well floor and 0.5 × the default dispense rate
          BLOW OUT at 4 mm below the receiving-well rim

          IF tip policy is Fresh:
              DISCARD the tip after this transfer

      IF tip policy is Reuse:
          DISCARD the tip after the fourth transfer

END PROCEDURE
```



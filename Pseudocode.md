#  Pseudocode - Genetic manipulation of cells in high-throughput  
Code -
Code -
# Code A - 
## Forward-Dye Delivery Test – OT-2 Execution Script

**Purpose**

Compare fluorescein delivery across four successive 20 µL transfers using fresh or reused tips at 5 and 6 mm above the receiving-well floor. Run tip-contact controls at 3 mm.

**Inputs**

- `RUNS` and `CONTROL_RUNS`, which define each run’s source well, four receiving wells in dispense order, dispense height, and tip policy.
- A reservoir with fluorescein in A1 and clear buffer in A7.
- Two 96-well plates, a P300 for plate preparation, and a P20 for fluorescein transfers.

**Outputs**

- A receiving plate with 72 assay wells, each receiving 100 µL buffer and a nominal 20 µL fluorescein transfer.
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
          WAIT 1 second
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

# Optimisation Workflow
### 1. Dispense Height and Tip Reuse (Code B)

Dr Maria Weinert observed that when the same tip is used to dispense repeatedly from a shared source, the siRNA-Lipofectamine mixture can coat the outside of the tip. By around the 4th dispense, liquid can spread up the tip and change how the drop forms, making delivery inconsistent. During manual pipetting, she can see when a drop does not release cleanly, so she touches the tip to the culture medium and then discards it. 

We compared 2 dispense heights, 4.5 mm and 5.5 mm. Dispensing from above the medium can lead to inconsistent delivery, especially when the same tip is reused. At both selected heights, the hanging drop could merge directly with the receiving liquid before detaching, while the pipette tip stayed above the surface. This also reduced the risk of medium carryback. This tested if delivery remained consistent across 4 consecutive dispenses at each height with fresh and reused tips.

All heights are measured from the well floor.
- **5.5 mm** — The 20 µL dispense formed approximately two larger drops.
- **4.5 mm** — The first small drop detached before reaching the liquid. Later drops merged with the surface as the liquid level rose. Lowering the tip further risked submerging it.
- **3.0 mm (tip-contact control)** — The tip contacted the receiving liquid.

At each height, the OT-2 dispensed fluorescein into 4 consecutive wells containing buffer to model transfection into wells containing cell culture medium. A fresh tip for each dispense was compared with one tip reused across all 4 wells. Fluorescence was measured in each receiving well to determine if the 4th dispense delivered less dye or was more variable when the tip was reused, and which height gave more consistent delivery. The aim was to identify when tip reuse gave consistent delivery or if fresh tips were better.

### 2. Medium Carryback (Code B)
This tested if liquid from the receiving wells was carried back into the source well when the same tip was reused to dispense the same siRNA–Lipofectamine mixture into multiple wells. At 4.5 and 5.5 mm, the hanging drop could merge with the receiving liquid while the tip stayed above the surface. This allowed us to test if contact between the drop and the liquid could lead to carryback to the source wells. The 3.0 mm positive control modelled direct contact between the tip and the culture medium before the tip returned to aspirate more siRNA-Lipofectamine mixture. Even small volumes of culture medium carried back over repeated transfers could accumulate in the source well, potentially diluting the siRNA-Lipofectamine mixture and reducing the amount of siRNA delivered to later wells.

The OT-2 dispensed 20 µL of clear buffer from one source well into 4 separate wells containing 100 µL of fluorescein each. Fluorescence was measured in the initially clear source wells after the 4 transfers. A4 and B4 had only buffers, which served as blanks.


## Adapting and Customising the Framework



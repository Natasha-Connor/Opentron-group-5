#  Genetic manipulation of cells in high-throughput  
Introduction of genetic material by transfection for in-vitro cell manipulation
# Authors
- **Hyejeong Kang** 
- **Sonam** 
- **Natasha**
# Table of contents
# Overview
This project adapts a siRNA transfection workflow for automated use in a 96-well plate on the Opentrons OT-2. The volumes are scaled down tenfold while keeping the concentration. Each well contains 100 µL of culture medium and receives 20 µL of siRNA–Lipofectamine complex mixture.

The 10 µM siRNA working solution and Lipofectamine are diluted separately in Opti-MEM. The scaled recipe uses the equivalent of 0.2 µL of each reagent in 10 µL of Opti-MEM at a reagent-to-medium volume ratio of 1:50. The two solutions were combined in equal volumes and incubated for 20 min at room temperature. A 20 µL aliquot of the resulting siRNA-Lipofectamine complex suspension was added to each well containing 100 µL of culture medium.

# Optimisation Workflow
## Dispense Height and Tip Reuse (Code B)
Dr Maria Weinert observed that when the same tip is used to dispense repeatedly from a shared source, the siRNA-Lipofectamine mixture can coat the outside of the tip. By around the 4th dispense, liquid can spread up the tip and change how the drop forms, making delivery inconsistent. During manual pipetting, she can see when a drop does not release cleanly, so she touches the tip to the culture medium and then discards it. 

We compared 2 dispense heights, 4.5 mm and 5.5 mm. Dispensing from above the medium can lead to inconsistent delivery, especially when the same tip is reused. At both selected heights, the hanging drop could merge directly with the receiving liquid before detaching, while the pipette tip stayed above the surface. This also reduced the risk of medium carryback. This tested if delivery remained consistent across 4 consecutive dispenses at each height with fresh and reused tips.

All heights are measured from the well floor.
- **5.5 mm** — The 20 µL dispense formed approximately two larger drops.
- **4.5 mm** — The first small drop detached before reaching the liquid. Later drops merged with the surface as the liquid level rose. Lowering the tip further risked submerging it.
- **3.0 mm (tip-contact control)** — The tip contacted the receiving liquid.

At each height, the OT-2 dispensed fluorescein into 4 consecutive wells containing buffer to model transfection into wells containing cell culture medium. A fresh tip for each dispense was compared with one tip reused across all 4 wells. Fluorescence was measured in each receiving well to determine if the 4th dispense delivered less dye or was more variable when the tip was reused, and which height gave more consistent delivery. The aim was to identify when tip reuse gave consistent delivery or if fresh tips were better.

## Medium Carryback (Code B)
This tested if liquid from the receiving wells was carried back into the source well when the same tip was reused to dispense the same siRNA–Lipofectamine mixture into multiple wells. At 4.5 and 5.5 mm, the hanging drop could merge with the receiving liquid while the tip stayed above the surface. This allowed us to test if contact between the drop and the liquid could lead to carryback to the source wells. The 3.0 mm positive control modelled direct contact between the tip and the culture medium before the tip returned to aspirate more siRNA-Lipofectamine mixture. Even small volumes of culture medium carried back over repeated transfers could accumulate in the source well, potentially diluting the siRNA-Lipofectamine mixture and reducing the amount of siRNA delivered to later wells.

The OT-2 dispensed 20 µL of clear buffer from one source well into 4 separate wells containing 100 µL of fluorescein each. Fluorescence was measured in the initially clear source wells after the 4 transfers. A4 and B4 had only buffers, which served as blanks.


##

fghfht

gyjg


### gfdh



#  Genetic manipulation of cells in high-throughput  
Introduction of genetic material by transfection for in-vitro cell manipulation
# Authors
- **Hyejeong Kang** 
- **Sonam** 
- **Natasha**
# Table of contents
# Overview
This project adapts a manual siRNA transfection workflow for automated use in a 96-well plate on the Opentrons OT-2.
# Optimisation Workflow
## Dispense Height and Tip Reuse (Code A)
Dr Maria Weinert observed that when the same tip is used to dispense repeatedly from a shared source, the siRNA–Lipofectamine mixture can coat the outside of the tip. By around the 4th dispense, liquid can spread up the tip and change how the drop forms, making delivery inconsistent. During manual pipetting, she can see when a drop does not release cleanly, so she touches the tip to the culture medium and then discards it. 

We compared 2 dispense heights, 4.5 mm and 5.5 mm. Dispensing from above the medium can lead to inconsistent delivery, especially when the same tip is reused. At both selected heights, the hanging drop could merge directly with the receiving liquid before detaching, while the pipette tip stayed above the surface. This also reduced the risk of medium carryback. This tested if delivery remained consistent across 4 consecutive dispenses at each height with fresh and reused tips.

All heights are measured from the well floor.
- **5.5 mm** — The 20 µL dispense formed approximately two larger drops.
- **4.5 mm** — The first small drop detached before reaching the liquid. Later drops merged with the surface as the liquid level rose. Lowering the tip further risked submerging it.
- **3.0 mm (tip-contact control)** — The tip contacted the receiving liquid.

At each height, the OT-2 dispensed fluorescein into 4 consecutive wells containing buffer to model transfection into wells containing cell culture medium. A fresh tip for each dispense was compared with one tip reused across all 4 wells. Fluorescence was measured in each receiving well to determine if the 4th dispense delivered less dye or was more variable when the tip was reused, and which height gave more consistent delivery. The aim was to identify when tip reuse gave consistent delivery or if fresh tips were better.


## 
##

fghfht

gyjg


### gfdh



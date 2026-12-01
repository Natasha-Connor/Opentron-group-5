# Team 5 transfection - OT-2
# Building-block commands only.

from opentrons import protocol_api
from opentrons.types import Point

metadata = {
    "apiLevel": "2.19",
    "protocolName": "Team 5 transfection",
    "author": "Team 5",
}

###Settings 
DRY_RUN = False                      # True = no liquid, tips go back in the rack

RESERVOIR = "4ti0131_12_reservoir_21000ult"  # TO BE REPLACED
PLATE = "costar3370flatbottomtransparent_96_wellplate_200ul" # TO BE REPLACED
TIPS_left = "opentrons_96_tiprack_300ul"
TIPS_right = "opentrons_96_tiprack_20ul" #Check this name

#Parameters
MIX_REPS = 3
TOUCH_SPEED = 20   # mm/s for touch tip (Opentrons default is 60; lower = gentler)
MIX_VOL_BIG = 60      # uL
MIX_VOL_SMALL = 12      # uL

#Genetic material reagent 
XNA_vol = 2 #uL siRNA
XNA_diluent_vol = 18 #uL of nuclease-free water
transf_medium_vol = 100 #opti-MEM
working_solution_vol = 2 #ul of the XNA - XNA diluent solution


def run(protocol: protocol_api.ProtocolContext):

    # Labware: plate slot 1, reservoir slot 2, small tips slot 4, large tips slot 5
    plate = protocol.load_labware(PLATE, 1)
    reservoir = protocol.load_labware(RESERVOIR, 2)
    tiprack_20 = protocol.load_labware(TIPS_right, 4)
    tiprack_300 = protocol.load_labware(TIPS_left, 5)

#single pipette 20 ul
    p20 = protocol.load_instrument("p20_single_gen2", "right", tip_racks=[tiprack_20])
    p20.flow_rate.aspirate = 94
    p20.flow_rate.dispense = 94
    p20.flow_rate.blow_out = 150
#single pipette 300 ul
    p300 = protocol.load_instrument("p300_single_gen2", "left", tip_racks=[tiprack_300])
    p300.flow_rate.aspirate = 94
    p300.flow_rate.dispense = 94
    p300.flow_rate.blow_out = 150

    XNA = reservoir["A1"]          #DNA or RNA
    XNA_diluent = reservoir["A2"]       #Reagent the genetic material is mixed with    
    transf_medium = reservoir["A3"]
    lipo = reservoir["A4"]       #Lipofectamine

    waste = reservoir["A12"]       # empty, liquid waste
    wells = plate.rows()

    def done_with_tips_20():     # drop or return tips depending on DRY_RUN
        p20.return_tip() if DRY_RUN else p20.drop_tip()
  
    def done_with_tips_300():     # drop or return tips depending on DRY_RUN
        p300.return_tip() if DRY_RUN else p300.drop_tip()
    
    def take300(vol, well, height):    
        # slow aspirate, short pause so liquid settles, slow exit so no drops cling
        p300.aspirate(vol, well.bottom(height), rate=0.5)
        protocol.delay(seconds=0.5)
 
    def take20(vol, well, height):    
        # slow aspirate, short pause so liquid settles, slow exit so no drops cling
        p20.aspirate(vol, well.bottom(height), rate=0.5)
        protocol.delay(seconds=0.5)

    def mix300(well):  ## Although, Opentrons have a built-in mix command, we set separate aspirate and dispense rates to avoid splashing and bubbles. 
        # slow up, fast down to mix; last stroke slow so the tip drains
        for i in range(MIX_REPS):
            p300.aspirate(MIX_VOL_BIG, well.bottom(1), rate=0.2)
            p300.dispense(MIX_VOL_BIG, well.bottom(3),
                          rate=0.25 if i == MIX_REPS - 1 else 1.5, push_out=0)

    def mix20(well):  ## Although, Opentrons have a built-in mix command, we set separate aspirate and dispense rates to avoid splashing and bubbles. 
        # slow up, fast down to mix; last stroke slow so the tip drains
        for i in range(MIX_REPS):
            p20.aspirate(MIX_VOL_SMALL, well.bottom(1), rate=0.5)
            p20.dispense(MIX_VOL_SMALL, well.bottom(3),
                          rate=0.25 if i == MIX_REPS - 1 else 1.5, push_out=0)
            
    # 1. Preparation of siRNA Working Solution - putting it into 0,0
    # Should we first wash the pipettes in nuclease-free water?
    p20.pick_up_tip()
    take20(XNA_vol, XNA, 1)
    p20.dispense(XNA_vol, location = wells[0][0].bottom(2))
    p20.blow_out(wells[0][0].top(-2))                  # empty the tip fully
    done_with_tips_20()
    p20.pick_up_tip()
    take20(XNA_diluent_vol, XNA_diluent, 1)
    p20.dispense(XNA_diluent_vol, location = wells[0][0].bottom(2))
    p20.blow_out(wells[0][0].top(-2))                  # empty the tip fully
    mix20(wells[0][0])
    done_with_tips_20()
    working_solution = wells[0][0]

    # 2. Prepare siRNA solution
    # 2a - RNA and opti-MEM
    p20.pick_up_tip()
    take20(working_solution_vol, working_solution, 1)
    p20.dispense(working_solution_vol, location = wells[1][0].bottom(2))
    p20.blow_out(wells[1][0].top(-2))                  # empty the tip fully
    done_with_tips_20()
    p300.pick_up_tip()
    take300(transf_medium_vol, transf_medium, 1)
    p300.dispense(transf_medium_vol, location = wells[1][0].bottom(2))
    p300.blow_out(wells[1][0].top(-2))                  # empty the tip fully
    mix300(wells[1][0])
    done_with_tips_300()
    XNA_solution = wells[1][0]

    # 2b - Lipofectamine and opti-MEM
    p20.pick_up_tip()
    take20(working_solution_vol, lipo, 1)
    p20.dispense(working_solution_vol, location = wells[2][0].bottom(2))
    p20.blow_out(wells[2][0].top(-2))                  # empty the tip fully
    done_with_tips_20()
    p300.pick_up_tip()
    take300(transf_medium_vol, transf_medium, 1)
    p300.dispense(transf_medium_vol, location = wells[2][0].bottom(2))
    p300.blow_out(wells[2][0].top(-2))                  # empty the tip fully
    mix300(wells[2][0])
    done_with_tips_300()
    lipo_opti_solution = wells[2][0]

    # 3 - forming siRNA-Lipofectamine Complexes:
    p300.pick_up_tip()
    take300(100, XNA_solution, 1)
    p300.dispense(100, location = wells[3][0].bottom(2))
    p300.blow_out(wells[3][0].top(-2))                  # empty the tip fully
    done_with_tips_300()

    p300.pick_up_tip()
    take300(100, lipo_opti_solution, 1)
    p300.dispense(100, location = wells[3][0].bottom(2))
    p300.blow_out(wells[3][0].top(-2))                  # empty the tip fully
    mix300(wells[3][0])
    done_with_tips_300()
    step3_solution = wells[3][0]
    protocol.delay(minutes=20) #Allow the mixture to incubate at room temperature for 20 minutes
        #to enable the formation of transfection complexes.

    # 4 - Transfection of cells. Add the 200 μL siRNA-Lipofectamine complex dropwise to different 
    # areas of the well to ensure even distribution.
    p300.pick_up_tip()
    take300(200, step3_solution, 1)
    p300.dispense(40, location = wells[4][0].bottom(2)) #1

    offset1 = wells[4][0].bottom(2).move(Point(x=1, y=0, z=0))
    p300.dispense(40, location = offset1) #2

    offset2 = wells[4][0].bottom(2).move(Point(x=-1, y=0, z=0))
    p300.dispense(40, location = offset2) #3

    offset3 = wells[4][0].bottom(2).move(Point(x=0, y=1, z=0))
    p300.dispense(40, location = offset3) #4

    offset4 = wells[4][0].bottom(2).move(Point(x=0, y=-1, z=0))
    p300.dispense(40, location = offset4) #5

    p300.blow_out(wells[4][0].top(-2))                  # empty the tip fully
    done_with_tips_300()

import numpy as np
from Python_Translation_orbital.Phase_Space_Map import Phase_Space_Map
from Python_Translation_orbital.RMSBootstrapSTD import RMSBootstrapSTD
from Python_Translation_orbital.WithinEpsilon import WithinEpsilon
from Python_Translation_orbital.simAnneal.spmd_Single_Thread import spmd_Single_Thread
from Python_Translation_orbital.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation_orbital.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation_orbital.Propagator_add_particle import Propagate


# def Particle_Addition_Common( Current_time_index, time_vector,
#     Monte_Carlo_Sample, Removed_Particles,
#     Propagator_Object, Propagator_Inputs, QoI_Func, Phase_Space_Inputs,
#     AMC_Parameters ):
def Particle_Addition_Common( Current_time_index, time_vector,
    Monte_Carlo_Sample, Removed_Particles,
    Propagator_Inputs, QoI_Func, Phase_Space_Inputs,
    AMC_Parameters ):

    #----- book-keeping for the data structure --------------------------------

    out = {}

#    print(Monte_Carlo_Sample[Current_time_index]['QoI'])

    out["Initial_Sample"]          = Monte_Carlo_Sample[Current_time_index]["Initial_Sample"]
    out["Initial_Ensamble"]        = Monte_Carlo_Sample[Current_time_index]["Initial_Ensamble"]
    out["Propagated_Particles"]    = Monte_Carlo_Sample[Current_time_index]["Propagated_Particles"]
    out["Discrep_vals"]            = Monte_Carlo_Sample[Current_time_index]["Discrep_vals"]
    out["Accuracy"]                = Monte_Carlo_Sample[Current_time_index]["Accuracy"]
    out["QoI"]                     = Monte_Carlo_Sample[Current_time_index]["QoI"]

    #passed back and stored for when particle addition terminates at a specific time
    out["New_Sam_U"]               = Monte_Carlo_Sample[Current_time_index]["Initial_Sample"]
    #used internally for spmd
    in_spmd = {}
    in_spmd["New_Sam_U"]           = Monte_Carlo_Sample[Current_time_index]["Initial_Ensamble"]
    T = 10
    in_spmd['T'] = T
    #list of particles to add at the end
    out["New_Initial_Sample"] = []
    out["Initial_New_Particles"]    = []
    out["Propagated_New_Particles"] = []
    New_QoI_Values = []
    out["Discrep_vals"] = {}
    #In case particles are not added
    Local_Propagator_Inputs = {}
    Local_Propagator_Inputs["Noise_Ensamble"] = []
    Local_Propagator_Inputs["White_Noise"] = []

    New_Prop_Inputs = {}
    New_Prop_Inputs["Noise_Ensamble"] = []
    New_Prop_Inputs["White_Noise"] = []

    while (out['Accuracy'] > AMC_Parameters['Accuracy_Upper_Bound']).any():
        # Check if there is any previously "halted" particles

        Num_removed = len(Removed_Particles['Initial_Particles'])
        if Num_removed > 1:
            print("This situation will never happen right now")
        else:
            number_added_particles = 0
            Local_New_Initial_Sample = []

            Normalization_factor = np.mean(out['QoI']) / 100

            Norm_Acc = []

            #for norm_index in range(len(Normalization_factor)):
            for norm_index in range(1):
                # if Normalization_factor[norm_index] == 0 or np.isnan(Normalization_factor[norm_index]):
                #     Normalization_factor[norm_index] = 1
                # print("________________________________")
                # print(out['Accuracy'])
                # print(Normalization_factor[norm_index])
                Norm_Acc.append(out['Accuracy'] / Normalization_factor)

            while (out["Accuracy"] > AMC_Parameters["Accuracy_Upper_Bound"]).any():

                # TO DO:
                # i should add a diagram/ naming convetion focused around
                # the local versus later changed particle variables here

                number_added_particles += AMC_Parameters["cores"]

                if "Part_1" not in out["Discrep_vals"]:

                    out["Discrep_vals"]["Part_1"] = 0
                    out["Discrep_vals"]["Part_2"] = 0

                    print(out['Propagated_Particles'].shape)
                    print(out['Initial_Ensamble'].shape)
                    a,b,c = total_discrepancy_compute(out['Initial_Ensamble'])
                    a,b,c = discrepancy_compute(in_spmd['New_Sam_U'],2,b,c)
                    # print(in_spmd)
                    # print("SSSSSSSSSSSSS")
                    out["Discrep_vals"]["Part_1"] = b
                    out["Discrep_vals"]["Part_2"] = c
                # passing the entire out.* structure to spmd_simulatedAnnealing is excessive
                Initial_Sample, out["Discrep_vals"]["Part_1"], out["Discrep_vals"]["Part_2"],_ = spmd_Single_Thread(
                    in_spmd, out["Discrep_vals"]["Part_1"], out["Discrep_vals"]["Part_2"],
                    AMC_Parameters["N"] + AMC_Parameters["Dim_Noise"], AMC_Parameters["cores"])

                in_spmd['T'] = T
                if len(out["New_Initial_Sample"]) == 0:
                    out["New_Initial_Sample"] = Initial_Sample
                else:
                    out["New_Initial_Sample"] = np.append(out["New_Initial_Sample"], Initial_Sample,
                                                      axis=0)  # the initial ssample gets added to every time
                #print(Initial_Sample)
                # in_spmd.New_Sam_U stores the sample just added by
                # spmd_simulatedAnnealing but particles are added to the persistent variable at the top of the routine
                in_spmd["New_Sam_U"] = Initial_Sample

                assert (in_spmd["New_Sam_U"].shape[0] == AMC_Parameters["cores"])

                # out.New_Sam_U stores the last sample added via spmd, it has not yet been placed in the persistent variables
                # passed outside of Particle_Addition_Common as we will not re-enter spmd_simulatedAnnealing
                out["New_Sam_U"] = in_spmd["New_Sam_U"]

                if len(Local_New_Initial_Sample) == 0:
                    Local_New_Initial_Sample = Initial_Sample
                else:
                    Local_New_Initial_Sample = np.append(Local_New_Initial_Sample, Initial_Sample, axis=0)

                if number_added_particles >= AMC_Parameters['Accuracy_check_frequency']:
                    Initial_Particles_To_Add_With_Noise = Phase_Space_Map(Local_New_Initial_Sample,
                                                                          Phase_Space_Inputs['Distribution_Type'],
                                                                          Phase_Space_Inputs['Distribution_Parameters'])
                    number_added_particles = 0
                    Local_New_Initial_Sample = []
                    Initial_Particles_To_Add = Initial_Particles_To_Add_With_Noise[:, :AMC_Parameters['N']]
                    if len(out['Initial_New_Particles'] )==0:
                        out['Initial_New_Particles']  = Initial_Particles_To_Add
                    else:
                        out['Initial_New_Particles'] = np.concatenate((out['Initial_New_Particles'], Initial_Particles_To_Add))
                    Local_Propagator_Inputs = Propagator_Inputs
                    if AMC_Parameters['Dim_Noise'] != 0:
                        Initial_Noise_Draw = Initial_Particles_To_Add_With_Noise[:, AMC_Parameters['N']:]
                        Local_Propagator_Inputs.Noise_Ensamble = Initial_Noise_Draw
                        White_Noise = np.random.randn(Initial_Noise_Draw.shape[0], 1)
                        Local_Propagator_Inputs['White_Noise'] = White_Noise
                        if len(New_Prop_Inputs['Noise_Ensamble']) == 0:
                            New_Prop_Inputs['Noise_Ensamble'] = Initial_Noise_Draw
                        else:
                            New_Prop_Inputs['Noise_Ensamble'] = np.concatenate(
                                (New_Prop_Inputs['Noise_Ensamble'], Initial_Noise_Draw))
                        if len(New_Prop_Inputs['White_Noise']) == 0:
                            New_Prop_Inputs['White_Noise'] = White_Noise
                        else:
                            New_Prop_Inputs['White_Noise'] = np.concatenate((New_Prop_Inputs['White_Noise'], White_Noise))

                    Particles_Being_Propagated = Initial_Particles_To_Add

                    if Current_time_index > 1:  # if time has passed than propegate, otherwise don't care
                        start_time_index = 2
                        for Local_time_index in range(start_time_index, Current_time_index + 1):
                            Local_Propagator_Inputs["Initial_Time"] = time_vector[Local_time_index - 1]
                            Local_Propagator_Inputs["Final_Time"] = time_vector[Local_time_index]

                            # Particles_Being_Propagated, _, _, Local_Propagator_Inputs = Propagator_Object.Propagate(
                            #     Local_Propagator_Inputs, Particles_Being_Propagated)
                            Particles_Being_Propagated, _, _, Local_Propagator_Inputs = Propagate(
                                Local_Propagator_Inputs, Particles_Being_Propagated)
             
                                    
                                    
                        if len(out["Propagated_New_Particles"])==0:
                            out["Propagated_New_Particles"] = Particles_Being_Propagated
                        else:
                            out["Propagated_New_Particles"] = np.append(out["Propagated_New_Particles"],
                                                                    Particles_Being_Propagated, axis=0)
                    else:
                        if len(out["Propagated_New_Particles"]) == 0:

                            out["Propagated_New_Particles"] = Particles_Being_Propagated
                        else:
                            out["Propagated_New_Particles"] = np.append(out["Propagated_New_Particles"],
                                                                        Particles_Being_Propagated, axis=0)

                    New_QoI_Values = QoI_Func(out['Propagated_New_Particles'])

                    Local_QoI = np.concatenate([out['QoI'], New_QoI_Values], axis=0)

                    out['Accuracy'] = RMSBootstrapSTD(Local_QoI, AMC_Parameters['Number_Resample_Bootstrap'])

                    # needs to be recomputed based on Local_QoI
                    Normalization_factor = np.mean(Local_QoI) / len(Local_QoI)  # percentage normalization factor

                    #for norm_index in range(Normalization_factor.shape[1]):
                    for norm_index in range(1):
                        # if Normalization_factor[0, norm_index] == 0 or np.isnan(
                        #         Normalization_factor[0, norm_index]):  # if vecotr is empty or mean QOI value is 0
                        #     Normalization_factor[0, norm_index] = 1
                        #Norm_Acc[norm_index] = out['Accuracy'][norm_index] / Normalization_factor[0, norm_index]
                        Norm_Acc[norm_index] = out['Accuracy'] / Normalization_factor
                    print(f"---Added total of {New_QoI_Values.shape[0]} new particles---")
                    print(f"***Current ensemble size of {Local_QoI.shape[0]}")
                    print(f"***Current norm. accuracy {Norm_Acc}")
                    print(f"***Current accuracy {out['Accuracy']}")
                    print("-------------------------------------")
    # Add particles to current ensambles
    if len(out['New_Initial_Sample']) > 0:
        out['Initial_Sample'] = np.concatenate([out['Initial_Sample'], out['New_Initial_Sample']], axis=0)
    if len(out['Initial_New_Particles']) > 0:
        out['Initial_Ensamble'] = np.concatenate([out['Initial_Ensamble'], out['Initial_New_Particles']], axis=0)
    if len(out['Propagated_New_Particles']) > 0:
        out['Propagated_Particles'] = np.concatenate([out['Propagated_Particles'], out['Propagated_New_Particles']], axis=0)
    # QoI and accuracy are already updated above and don't need the particle treatment
    if len(New_QoI_Values) > 0:
        out['QoI'] = np.concatenate([out['QoI'], New_QoI_Values], axis=0)

    # We add in the Noise_Ensamble of the new particles
    # to the Nosie Ensamble we previously had
    if AMC_Parameters['Dim_Noise'] != 0:
        Propagator_Inputs.Noise_Ensamble = np.concatenate(
            [Propagator_Inputs.Noise_Ensamble, New_Prop_Inputs.Noise_Ensamble], axis=0)
        Propagator_Inputs.White_Noise = np.concatenate([Propagator_Inputs.White_Noise, New_Prop_Inputs.White_Noise],
                                                       axis=0)

    num_samples = out['Initial_Ensamble'].shape[0]
    if num_samples == 0:
        num_samples += 1
    out['Discrep_vals']['Discrepency'] = (13 / 12) ** (AMC_Parameters['N'] + AMC_Parameters['Dim_Noise']) + (
                (-2) * (out['Discrep_vals']['Part_1']) + (out['Discrep_vals']['Part_2']) / num_samples) / num_samples

    out['Propagator_Inputs'] = Propagator_Inputs
    # not just a unit test, the particle additon should fail if it adds
    # the inccorrect amount of particles to any of the 3 stages of sample->
    # ensamble -> Propagated ensamble

    assert out['Initial_Sample'].shape[0] == out['Initial_Ensamble'].shape[0]
    assert out['Initial_Sample'].shape[0] == out['Propagated_Particles'].shape[0]
    assert out['Initial_Sample'].shape[0] == out['QoI'].shape[0]
    #print(out['New_Sam_U'],out['Initial_Sample'])


    # Asserts to check the Simulated annealing structure
    assert np.array(out['New_Sam_U']).shape[0] == AMC_Parameters['cores']

#    print(out['New_Sam_U'])
#    print(out['Initial_Sample'])
    assert WithinEpsilon(out['New_Sam_U'], out['Initial_Sample'], np.finfo(float).eps)

    return out

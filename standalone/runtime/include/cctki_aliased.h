/* Aliased functions (Cactus "function aliasing") visible to all thorns. */
#ifndef CCTKI_ALIASED_H
#define CCTKI_ALIASED_H
#include "cctk_Types.h"
#ifdef __cplusplus
extern "C" {
#endif
/* provided by MoL */
CCTK_INT MoLRegisterEvolved(CCTK_INT EvolvedIndex, CCTK_INT RHSIndex);
CCTK_INT MoLRegisterEvolvedSlow(CCTK_INT EvolvedIndex, CCTK_INT RHSIndexSlow);
CCTK_INT MoLRegisterConstrained(CCTK_INT ConstrainedIndex);
CCTK_INT MoLRegisterSaveAndRestore(CCTK_INT SandRIndex);
CCTK_INT MoLRegisterEvolvedGroup(CCTK_INT EvolvedIndex, CCTK_INT RHSIndex);
CCTK_INT MoLRegisterEvolvedGroupSlow(CCTK_INT EvolvedIndex, CCTK_INT RHSIndexSlow);
CCTK_INT MoLRegisterConstrainedGroup(CCTK_INT ConstrainedIndex);
CCTK_INT MoLRegisterSaveAndRestoreGroup(CCTK_INT SandRIndex);
CCTK_INT MoLChangeToEvolved(CCTK_INT EvolvedIndex, CCTK_INT RHSIndex);
CCTK_INT MoLChangeToEvolvedSlow(CCTK_INT EvolvedIndex, CCTK_INT RHSIndexSlow);
CCTK_INT MoLChangeToConstrained(CCTK_INT ConstrainedIndex);
CCTK_INT MoLChangeToSaveAndRestore(CCTK_INT SandRIndex);
CCTK_INT MoLChangeToNone(CCTK_INT RemoveIndex);
CCTK_INT MoLQueryEvolvedRHS(CCTK_INT EvolvedIndex);
CCTK_INT MoLNumIntegratorSubsteps(void);
/* provided by the runtime (Boundary, NaNChecker, driver) */
CCTK_INT Boundary_SelectVarForBC(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT boundary_width,
                                 CCTK_INT table_handle, CCTK_STRING var_name, CCTK_STRING bc_name);
CCTK_INT Boundary_SelectGroupForBC(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT boundary_width,
                                   CCTK_INT table_handle, CCTK_STRING group_name, CCTK_STRING bc_name);
CCTK_INT Boundary_SelectVarForBCI(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT boundary_width,
                                  CCTK_INT table_handle, CCTK_INT var_index, CCTK_STRING bc_name);
CCTK_INT Boundary_SelectGroupForBCI(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT boundary_width,
                                    CCTK_INT table_handle, CCTK_INT group_index, CCTK_STRING bc_name);
CCTK_INT CheckVarsForNaN(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT report_max, CCTK_STRING vars,
                         CCTK_STRING check_for, CCTK_STRING action_if_found);
CCTK_INT EnableProlongating(CCTK_INT Status);
CCTK_INT Driver_GetValidRegion(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT vi, CCTK_INT tl);
void Driver_SetValidRegion(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT vi, CCTK_INT tl, CCTK_INT wh);
CCTK_INT GetRefinementLevel(CCTK_POINTER_TO_CONST cctkGH);
CCTK_INT Device_GetDevice(CCTK_POINTER_TO_CONST cctkGH);
CCTK_INT LinearCombination(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT var, CCTK_INT rl, CCTK_INT tl, CCTK_REAL scale,
                           const CCTK_INT *srcs, const CCTK_INT *tls, const CCTK_REAL *facts, CCTK_INT nsrcs);
CCTK_INT Accelerator_NotifyDataModified(CCTK_POINTER_TO_CONST cctkGH, const CCTK_INT *variables, const CCTK_INT *rls,
                                        const CCTK_INT *tls, CCTK_INT nvariables, CCTK_INT on_device);
CCTK_POINTER_TO_CONST GetMPICommWorld(CCTK_POINTER_TO_CONST cctkGH);
#ifdef __cplusplus
}
#endif
#endif

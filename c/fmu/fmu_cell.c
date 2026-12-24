/* FMI 2.0 co-simulation wrapper around batt_thermal.c (coupled 2RC + thermal cell).
 * The value references match modelDescription.xml written by scripts/build_fmu.py.
 * Communication steps longer than MAX_DT are split; the input is held over the step. */
#include <math.h>
#include <string.h>

#include "batt_thermal.h"
#include "fmi2Functions.h"
#include "fmu_guid.h"

#define MAX_DT 1.0

enum { VR_CURRENT, VR_T_AMB, VR_SOC0, VR_TEMP0, VR_Q_AH, VR_R_SCALE, N_SET,
       VR_VOLTAGE = N_SET, VR_SOC, VR_TEMP, VR_HEAT, N_VR };
enum { MODE_INSTANTIATED, MODE_INIT, MODE_STEP, MODE_TERMINATED };

typedef struct {
    double in[N_SET];
    cell_sim_t cell;
    int mode;
    fmi2CallbackFunctions cb;
} fmu_t;

static const double DEFAULTS[N_SET] = {0.0, 25.0, 1.0, 25.0, 2.778222, 1.0};

static void apply_start(fmu_t *m)
{
    cell_config_t c;
    cell_default_config(&c, m->in[VR_Q_AH]);
    c.r_scale = m->in[VR_R_SCALE];
    cell_init(&m->cell, &c, m->in[VR_SOC0], m->in[VR_TEMP0]);
}

const char *fmi2GetTypesPlatform(void) { return fmi2TypesPlatform; }
const char *fmi2GetVersion(void) { return fmi2Version; }

fmi2Status fmi2SetDebugLogging(fmi2Component c, fmi2Boolean on, size_t n, const fmi2String cat[])
{
    (void)c; (void)on; (void)n; (void)cat;
    return fmi2OK;
}

fmi2Component fmi2Instantiate(fmi2String name, fmi2Type type, fmi2String guid, fmi2String res,
                              const fmi2CallbackFunctions *cb, fmi2Boolean visible, fmi2Boolean log)
{
    (void)res; (void)visible; (void)log;
    if (!name || !cb || !cb->allocateMemory || !cb->freeMemory || type != fmi2CoSimulation) { return NULL; }
    if (!guid || strcmp(guid, FMU_GUID) != 0) { return NULL; }
    fmu_t *m = cb->allocateMemory(1, sizeof *m);
    if (!m) { return NULL; }
    m->cb = *cb;
    memcpy(m->in, DEFAULTS, sizeof m->in);
    m->mode = MODE_INSTANTIATED;
    apply_start(m);
    return m;
}

void fmi2FreeInstance(fmi2Component c)
{
    fmu_t *m = c;
    if (m) { m->cb.freeMemory(m); }
}

fmi2Status fmi2SetupExperiment(fmi2Component c, fmi2Boolean tol_def, fmi2Real tol, fmi2Real t0,
                               fmi2Boolean stop_def, fmi2Real t1)
{
    (void)c; (void)tol_def; (void)tol; (void)t0; (void)stop_def; (void)t1;
    return fmi2OK;
}

fmi2Status fmi2EnterInitializationMode(fmi2Component c)
{
    ((fmu_t *)c)->mode = MODE_INIT;
    return fmi2OK;
}

fmi2Status fmi2ExitInitializationMode(fmi2Component c)
{
    fmu_t *m = c;
    if (!(m->in[VR_Q_AH] > 0.0) || !(m->in[VR_R_SCALE] > 0.0)) { return fmi2Error; }
    apply_start(m);
    m->mode = MODE_STEP;
    return fmi2OK;
}

fmi2Status fmi2Terminate(fmi2Component c)
{
    ((fmu_t *)c)->mode = MODE_TERMINATED;
    return fmi2OK;
}

fmi2Status fmi2Reset(fmi2Component c)
{
    fmu_t *m = c;
    memcpy(m->in, DEFAULTS, sizeof m->in);
    m->mode = MODE_INSTANTIATED;
    apply_start(m);
    return fmi2OK;
}

fmi2Status fmi2SetReal(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Real v[])
{
    fmu_t *m = c;
    for (size_t k = 0; k < n; k++) {
        if (vr[k] >= N_SET || !isfinite(v[k])) { return fmi2Error; }
        if (vr[k] > VR_T_AMB && m->mode >= MODE_STEP) { return fmi2Error; }    /* fixed parameters */
        m->in[vr[k]] = v[k];
    }
    if (m->mode < MODE_STEP) { apply_start(m); }
    return fmi2OK;
}

fmi2Status fmi2GetReal(fmi2Component c, const fmi2ValueReference vr[], size_t n, fmi2Real v[])
{
    const fmu_t *m = c;
    for (size_t k = 0; k < n; k++) {
        switch (vr[k]) {
        case VR_VOLTAGE: v[k] = cell_terminal(&m->cell, m->in[VR_CURRENT]); break;
        case VR_SOC: v[k] = m->cell.soc; break;
        case VR_TEMP: v[k] = m->cell.temp; break;
        case VR_HEAT: v[k] = m->cell.heat; break;
        default:
            if (vr[k] >= N_VR) { return fmi2Error; }
            v[k] = m->in[vr[k]];
        }
    }
    return fmi2OK;
}

fmi2Status fmi2DoStep(fmi2Component c, fmi2Real t, fmi2Real h, fmi2Boolean no_set_prior)
{
    fmu_t *m = c;
    (void)t; (void)no_set_prior;
    if (m->mode != MODE_STEP || !(h > 0.0)) { return fmi2Error; }
    int n = (int)ceil(h / MAX_DT - 1e-6);
    n = n < 1 ? 1 : n;
    for (int k = 0; k < n; k++) { cell_step(&m->cell, m->in[VR_CURRENT], m->in[VR_T_AMB], h / n); }
    return isfinite(m->cell.temp) ? fmi2OK : fmi2Error;
}

/* No integer, boolean or string variables, no saved states or derivatives (capability flags are false). */
#define UNUSED_VR(c, vr, v) ((void)(c), (void)(vr), (void)(v), n ? fmi2Error : fmi2OK)
fmi2Status fmi2GetInteger(fmi2Component c, const fmi2ValueReference vr[], size_t n, fmi2Integer v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2GetBoolean(fmi2Component c, const fmi2ValueReference vr[], size_t n, fmi2Boolean v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2GetString(fmi2Component c, const fmi2ValueReference vr[], size_t n, fmi2String v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2SetInteger(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Integer v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2SetBoolean(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Boolean v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2SetString(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2String v[]) { return UNUSED_VR(c, vr, v); }
fmi2Status fmi2GetFMUstate(fmi2Component c, fmi2FMUstate *s) { (void)c; (void)s; return fmi2Error; }
fmi2Status fmi2SetFMUstate(fmi2Component c, fmi2FMUstate s) { (void)c; (void)s; return fmi2Error; }
fmi2Status fmi2FreeFMUstate(fmi2Component c, fmi2FMUstate *s) { (void)c; (void)s; return fmi2Error; }
fmi2Status fmi2SerializedFMUstateSize(fmi2Component c, fmi2FMUstate s, size_t *n) { (void)c; (void)s; (void)n; return fmi2Error; }
fmi2Status fmi2SerializeFMUstate(fmi2Component c, fmi2FMUstate s, fmi2Byte b[], size_t n) { (void)c; (void)s; (void)b; (void)n; return fmi2Error; }
fmi2Status fmi2DeSerializeFMUstate(fmi2Component c, const fmi2Byte b[], size_t n, fmi2FMUstate *s) { (void)c; (void)b; (void)n; (void)s; return fmi2Error; }
fmi2Status fmi2GetDirectionalDerivative(fmi2Component c, const fmi2ValueReference u[], size_t nu, const fmi2ValueReference k[],
                                        size_t nk, const fmi2Real dk[], fmi2Real du[])
{
    (void)c; (void)u; (void)nu; (void)k; (void)nk; (void)dk; (void)du;
    return fmi2Error;
}
fmi2Status fmi2SetRealInputDerivatives(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Integer o[], const fmi2Real v[])
{
    (void)c; (void)vr; (void)n; (void)o; (void)v;
    return fmi2Error;
}
fmi2Status fmi2GetRealOutputDerivatives(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Integer o[], fmi2Real v[])
{
    (void)c; (void)vr; (void)n; (void)o; (void)v;
    return fmi2Error;
}
fmi2Status fmi2CancelStep(fmi2Component c) { (void)c; return fmi2Error; }
fmi2Status fmi2GetStatus(fmi2Component c, const fmi2StatusKind s, fmi2Status *v) { (void)c; (void)s; (void)v; return fmi2Discard; }
fmi2Status fmi2GetRealStatus(fmi2Component c, const fmi2StatusKind s, fmi2Real *v) { (void)c; (void)s; (void)v; return fmi2Discard; }
fmi2Status fmi2GetIntegerStatus(fmi2Component c, const fmi2StatusKind s, fmi2Integer *v) { (void)c; (void)s; (void)v; return fmi2Discard; }
fmi2Status fmi2GetBooleanStatus(fmi2Component c, const fmi2StatusKind s, fmi2Boolean *v) { (void)c; (void)s; (void)v; return fmi2Discard; }
fmi2Status fmi2GetStringStatus(fmi2Component c, const fmi2StatusKind s, fmi2String *v) { (void)c; (void)s; (void)v; return fmi2Discard; }

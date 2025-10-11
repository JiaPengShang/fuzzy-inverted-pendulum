#include <algorithm>
#include "fuzzylogic.h"

/////////////////////////////////////////////////////////////////
// Rules (5×5 table from the paper)
/////////////////////////////////////////////////////////////////

// Map X-term and Y-term to an output term (paper LUT)
static inline short mapForceTerm(int xTerm, int yTerm) {
    // X: {NL, NS, ZE, PS, PL}
    // Y: {NL, NS, ZE, PS, PL}
    static const short lut[5][5] = {
        /* X=NL */ { out_nvl, out_nvl, out_nvl, out_nm,  out_ns },
        /* X=NS */ { out_nvl, out_nl,  out_nm,  out_ns,  out_ze },
        /* X=ZE */ { out_nl,  out_nm,  out_ze,  out_pm,  out_pl },
        /* X=PS */ { out_ze,  out_ps,  out_pm,  out_pl,  out_pvl },
        /* X=PL */ { out_ps,  out_pm,  out_pvl, out_pvl, out_pvl }
    };
    return lut[xTerm][yTerm];
}

void initFuzzyRules(fuzzy_system_rec *fl) {
    int r = 0;
    for (int xTerm = in_nl; xTerm <= in_pl; ++xTerm) {
        for (int yTerm = in_nl; yTerm <= in_pl; ++yTerm) {
            fl->rules[r].inp_index[0]     = INPUT_X;  // composite X
            fl->rules[r].inp_index[1]     = INPUT_Y;  // composite Y
            fl->rules[r].inp_fuzzy_set[0] = (short)xTerm;
            fl->rules[r].inp_fuzzy_set[1] = (short)yTerm;
            fl->rules[r].out_fuzzy_set    = mapForceTerm(xTerm, yTerm);
            ++r;
        }
    }
}

/////////////////////////////////////////////////////////////////
// Membership functions: five trapezoids [-4, -2, 0, 2, 4]
/////////////////////////////////////////////////////////////////

// Set 5 trapezoids for one input: NL, NS, ZE, PS, PL
static inline void set5TrapzForVar(trapezoid (&mf)[MAX_NO_OF_INP_REGIONS]) {
    // NL: left shoulder
    mf[in_nl] = init_trapz(-4.0f, -2.0f,  0.0f,  0.0f,  left_trapezoid);
    // NS: regular trapezoid
    mf[in_ns] = init_trapz(-4.0f, -2.0f, -2.0f,  0.0f,  regular_trapezoid);
    // ZE: regular trapezoid
    mf[in_ze] = init_trapz(-2.0f,  0.0f,  0.0f,  2.0f,  regular_trapezoid);
    // PS: regular trapezoid
    mf[in_ps] = init_trapz( 0.0f,  2.0f,  2.0f,  4.0f,  regular_trapezoid);
    // PL: right shoulder
    mf[in_pl] = init_trapz( 2.0f,  4.0f,  0.0f,  0.0f,  right_trapezoid);
}

void initMembershipFunctions(fuzzy_system_rec *fl) {
    set5TrapzForVar(fl->inp_mem_fns[INPUT_X]);
    set5TrapzForVar(fl->inp_mem_fns[INPUT_Y]);
}

/////////////////////////////////////////////////////////////////
// Fuzzy system init (paper parameters only)
/////////////////////////////////////////////////////////////////

void initFuzzySystem (fuzzy_system_rec *fl) {
    fl->no_of_inputs       = 2;   // X, Y
    fl->no_of_rules        = 25;  // 5×5
    fl->no_of_inp_regions  = 5;   // NL, NS, ZE, PS, PL
    fl->no_of_outputs      = 9;   // NVL..PVL

    // Composite weights (paper values)
    coefficient_A = 21.0f;  // angle
    coefficient_B = 1.15f;  // angle_dot
    coefficient_C = 2.0f;   // x
    coefficient_D = 2.0f;   // x_dot

    // Sugeno-0 constants (paper values)
    fl->output_values[out_nvl] = -150.0f;
    fl->output_values[out_nl ] = -120.0f;
    fl->output_values[out_nm ] =  -75.0f;
    fl->output_values[out_ns ] =  -37.5f;
    fl->output_values[out_ze ] =    0.0f;
    fl->output_values[out_ps ] =   37.5f;
    fl->output_values[out_pm ] =   75.0f;
    fl->output_values[out_pl ] =  120.0f;
    fl->output_values[out_pvl] =  150.0f;

    // Allocate rules
    fl->rules = (rule*)std::malloc((size_t)(fl->no_of_rules * sizeof(rule)));

    initFuzzyRules(fl);
    initMembershipFunctions(fl);
    fl->allocated = true;
}

/////////////////////////////////////////////////////////////////
// Trapezoid helpers
/////////////////////////////////////////////////////////////////

trapezoid init_trapz (float x1,float x2,float x3,float x4, trapz_type typ) {
    trapezoid trz;
    trz.a = x1; trz.b = x2; trz.c = x3; trz.d = x4; trz.tp = typ;

    switch (trz.tp) {
        case regular_trapezoid:
            trz.l_slope = 1.0f / (trz.b - trz.a);
            trz.r_slope = 1.0f / (trz.c - trz.d);
            break;
        case left_trapezoid:
            trz.r_slope = 1.0f / (trz.a - trz.b);
            trz.l_slope = 0.0f;
            break;
        case right_trapezoid:
            trz.l_slope = 1.0f / (trz.b - trz.a);
            trz.r_slope = 0.0f;
            break;
    }
    return trz;
}

float trapz (float x, trapezoid trz) {
    switch (trz.tp) {
        case left_trapezoid:
            if (x <= trz.a) return 1.0f;
            if (x >= trz.b) return 0.0f;
            return trz.r_slope * (x - trz.b);

        case right_trapezoid:
            if (x <= trz.a) return 0.0f;
            if (x >= trz.b) return 1.0f;
            return trz.l_slope * (x - trz.a);

        case regular_trapezoid:
            if ((x <= trz.a) || (x >= trz.d)) return 0.0f;
            if ((x >= trz.b) && (x <= trz.c)) return 1.0f;
            if ((x >= trz.a) && (x <= trz.b)) return trz.l_slope * (x - trz.a);
            if ((x >= trz.c) && (x <= trz.d)) return trz.r_slope * (x - trz.d);
    }
    return 0.0f;
}

/////////////////////////////////////////////////////////////////
// Utils
/////////////////////////////////////////////////////////////////

float min_of(float values[], int no_of_inps) {
    float val = values[0];
    for (int i = 1; i < no_of_inps; i++) {
        if (values[i] < val) val = values[i];
    }
    return val;
}

/////////////////////////////////////////////////////////////////
// Main fuzzy inference (with sum2==0 debug)
/////////////////////////////////////////////////////////////////

float fuzzy_system (float inputs[], fuzzy_system_rec fz) {
    int i, j;
    short variable_index, fuzzy_set;
    float sum1 = 0.0f, sum2 = 0.0f, weight;
    float m_values[MAX_NO_OF_INPUTS];

    for (i = 0; i < fz.no_of_rules; i++) {
        for (j = 0; j < fz.no_of_inputs; j++) {
            variable_index = fz.rules[i].inp_index[j];
            fuzzy_set = fz.rules[i].inp_fuzzy_set[j];
            m_values[j] = trapz(
                inputs[variable_index],
                fz.inp_mem_fns[variable_index][fuzzy_set]
            );
        }
        weight = min_of(m_values, fz.no_of_inputs);
        sum1 += weight * fz.output_values[fz.rules[i].out_fuzzy_set];
        sum2 += weight;
    }

    if (std::fabs(sum2) < TOO_SMALL) {
        std::cout << "\n[DEBUG] Sum2==0; inputs: X=" << inputs[INPUT_X]
                  << ", Y=" << inputs[INPUT_Y] << std::endl;
        return 0.0f;
    }

    return (sum1 / sum2);
}

/////////////////////////////////////////////////////////////////
// Free rules
/////////////////////////////////////////////////////////////////

void free_fuzzy_rules (fuzzy_system_rec *fz) {
    if (fz->allocated) {
        std::free(fz->rules);
    }
    fz->allocated = false;
}

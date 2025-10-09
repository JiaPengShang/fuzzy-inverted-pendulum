#include <algorithm>
#include "fuzzylogic.h"

/////////////////////////////////////////////////////////////////

//Initialise Fuzzy Rules

// map X-term and Y-term to an output term
static inline short mapForceTerm(int xTerm, int yTerm) {
    // strong action from X (stabilize pole),
    // Y gives small opposite correction to center the cart
    static const short lut[5][5] = {
        //      Y:   NL       NS       ZE       PS       PL
        /* X=NL */ { out_nvl, out_nl,  out_nm,  out_ns,  out_ze },
        /* X=NS */ { out_nl,  out_nm,  out_ns,  out_ze,  out_ps },
        /* X=ZE */ { out_nm,  out_ns,  out_ze,  out_ps,  out_pm },
        /* X=PS */ { out_ns,  out_ze,  out_ps,  out_pm,  out_pl },
        /* X=PL */ { out_ze,  out_ps,  out_pm,  out_pl,  out_pvl}
    };
    return lut[xTerm][yTerm];
}

void initFuzzyRules(fuzzy_system_rec *fl) {
    int r = 0;
    for (int xTerm = in_nl; xTerm <= in_pl; ++xTerm) {
        for (int yTerm = in_nl; yTerm <= in_pl; ++yTerm) {
            fl->rules[r].inp_index[0]     = INPUT_X;      // composite X
            fl->rules[r].inp_index[1]     = INPUT_Y;      // composite Y
            fl->rules[r].inp_fuzzy_set[0] = (short)xTerm;
            fl->rules[r].inp_fuzzy_set[1] = (short)yTerm;
            fl->rules[r].out_fuzzy_set    = mapForceTerm(xTerm, yTerm);
            ++r;
        }
    }
}



// helper: set 5 trapezoids for one variable on range [-4,4]
static inline void set5TrapzForVar(trapezoid (&mf)[MAX_NO_OF_INP_REGIONS]) {
    // NL: left shoulder
    mf[in_nl] = init_trapz(-4.0f, -2.5f, -2.5f, -1.5f, left_trapezoid);
    // NS: regular trapezoid
    mf[in_ns] = init_trapz(-2.5f, -1.5f, -0.5f,  0.0f, regular_trapezoid);
    // ZE: wider center
    mf[in_ze] = init_trapz(-0.7f, -0.2f,  0.2f,  0.7f, regular_trapezoid);
    // PS: regular trapezoid
    mf[in_ps] = init_trapz( 0.0f,  0.5f,  1.5f,  2.5f, regular_trapezoid);
    // PL: right shoulder
    mf[in_pl] = init_trapz( 1.5f,  2.5f,  4.0f,  4.0f, right_trapezoid);
}


void initMembershipFunctions(fuzzy_system_rec *fl) {
    // INPUT_X and INPUT_Y are the composite inputs
    set5TrapzForVar(fl->inp_mem_fns[INPUT_X]);
    set5TrapzForVar(fl->inp_mem_fns[INPUT_Y]);
}


void initFuzzySystem (fuzzy_system_rec *fl) {
    // 2 inputs per rule: X and Y (composite inputs)
    fl->no_of_inputs       = 2;
    // 5x5 rule table: X vs Y
    fl->no_of_rules        = 25;
    // 5 membership regions per input: NL, NS, ZE, PS, PL
    fl->no_of_inp_regions  = 5;
    // 9 output terms available
    fl->no_of_outputs      = 9;


    // Composite weights (pole-first tuning)
    coefficient_A = 5.0f;  // angle
    coefficient_B = 2.5f;  // angle_dot
    coefficient_C = 0.5f;  // x
    coefficient_D = 0.5f;  // x_dot


    // Sugeno-0 output constants (tune later)
    fl->output_values[out_nvl] = -150;
    fl->output_values[out_nl ] = -100;
    fl->output_values[out_nm ] =  -60;
    fl->output_values[out_ns ] =  -30;
    fl->output_values[out_ze ] =    0;
    fl->output_values[out_ps ] =   30;
    fl->output_values[out_pm ] =   60;
    fl->output_values[out_pl ] =  100;
    fl->output_values[out_pvl] =  150;

    fl->rules = (rule*)malloc((size_t)(fl->no_of_rules * sizeof(rule)));

    initFuzzyRules(fl);
    initMembershipFunctions(fl);
    fl->allocated = true;
}


//////////////////////////////////////////////////////////////////////////////

trapezoid init_trapz (float x1,float x2,float x3,float x4, trapz_type typ) {
	
   trapezoid trz;
   trz.a = x1;
   trz.b = x2;
   trz.c = x3;
   trz.d = x4;
   trz.tp = typ;
   switch (trz.tp) {
	   
      case regular_trapezoid:
         	 trz.l_slope = 1.0/(trz.b - trz.a);
         	 trz.r_slope = 1.0/(trz.c - trz.d);
         	 break;
	 
      case left_trapezoid:
         	 trz.r_slope = 1.0/(trz.a - trz.b);
         	 trz.l_slope = 0.0;
         	 break;
	 
      case right_trapezoid:
         	 trz.l_slope = 1.0/(trz.b - trz.a);
         	 trz.r_slope = 0.0;
         	 break;
   }  /* end switch  */
   
   return trz;
}  /* end function */

//////////////////////////////////////////////////////////////////////////////


//////////////////////////////////////////////////////////////////////////////
float trapz (float x, trapezoid trz) {
   switch (trz.tp) {
	   
      case left_trapezoid:
         	 if (x <= trz.a)
         	    return 1.0;
         	 if (x >= trz.b)
         	    return 0.0;
         	 /* a < x < b */
         	 return trz.r_slope * (x - trz.b);
	 
	 
      case right_trapezoid:
         	 if (x <= trz.a)
         	    return 0.0;
         	 if (x >= trz.b)
         	    return 1.0;
         	 /* a < x < b */
         	 return trz.l_slope * (x - trz.a);
	 
      case regular_trapezoid:
         	 if ((x <= trz.a) || (x >= trz.d))
         	    return 0.0;
         	 if ((x >= trz.b) && (x <= trz.c))
         	    return 1.0;
         	 if ((x >= trz.a) && (x <= trz.b))
         	    return trz.l_slope * (x - trz.a);
         	 if ((x >= trz.c) && (x <= trz.d))
         	    return  trz.r_slope * (x - trz.d);
         	    
	 }  /* End switch  */
	 
   return 0.0;  /* should not get to this point */
}  /* End function */

//////////////////////////////////////////////////////////////////////////////
float min_of(float values[],int no_of_inps) {
   int i;
   float val;
   val = values [0];
   for (i = 1;i < no_of_inps;i++) {
       if (values[i] < val)
	  val = values [i];
   }
   return val;
}



//////////////////////////////////////////////////////////////////////////////
float fuzzy_system (float inputs[],fuzzy_system_rec fz) {
   int i,j;
   short variable_index,fuzzy_set;
   float sum1 = 0.0,sum2 = 0.0,weight;
   float m_values[MAX_NO_OF_INPUTS];
	
   
   for (i = 0;i < fz.no_of_rules;i++) {
      for (j = 0;j < fz.no_of_inputs;j++) {
	   variable_index = fz.rules[i].inp_index[j];
	   fuzzy_set = fz.rules[i].inp_fuzzy_set[j];
	   m_values[j] = trapz(inputs[variable_index],
	       fz.inp_mem_fns[variable_index][fuzzy_set]);
	   } /* end j  */
      
       weight = min_of (m_values,fz.no_of_inputs);
				
       sum1 += weight * fz.output_values[fz.rules[i].out_fuzzy_set];
       sum2 += weight;
   } /* end i  */
 

if (fabs(sum2) < TOO_SMALL) {
  // Debug when membership coverage fails
  cout << "\n[DEBUG] Sum2==0; inputs: X=" << inputs[INPUT_X]
       << ", Y=" << inputs[INPUT_Y] << endl;
  return 0.0f;
}
   
   
   return (sum1/sum2);
}  /* end fuzzy_system  */

//////////////////////////////////////////////////////////////////////////////
void free_fuzzy_rules (fuzzy_system_rec *fz) {
   if (fz->allocated){
	   free (fz->rules);
	}
	
   fz->allocated = false;
   return;
}


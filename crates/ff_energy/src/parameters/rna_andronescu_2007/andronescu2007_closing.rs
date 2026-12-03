use crate::parameters::nn_parameterset::ClosingParams;

// AP, PA, IU, UI, CI, IC parameters are dummy parameters

pub static CLOSING_PEN37: ClosingParams = 
    /* [cl]:      AU     UA     CG     GC     GU     UG     AP     PA     IU     UI     CI     IC*/
               [  11,    11,     0,     0,    11,    11,    11,    11,    11,    11,     0,     0];


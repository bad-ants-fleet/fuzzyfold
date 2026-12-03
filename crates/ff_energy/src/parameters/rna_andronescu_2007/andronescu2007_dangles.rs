use crate::parameters::nn_parameterset::DangleParams;

pub static DANGLE5: DangleParams = [
    /* [cl] [D]:    A      C      G      U */
    /* [AU] */ [  -10,     0,    -3,   -23],
    /* [UA] */ [  -17,   -55,     0,   -23],
    /* [CG] */ [  -17,   -55,   -32,   -23],
    /* [GC] */ [  -17,   -55,   -32,   -23],
    /* [GU] */ [    0,     0,     0,   -23],
    /* [UG] */ [    0,   -55,     0,     0],
];

pub static DANGLE3: DangleParams = [
    /* [cl] [D]:    A      C      G      U */
    /* [AU] */ [  -17,   -55,   -96,   -23],
    /* [UA] */ [  -17,   -55,   -94,   -23],
    /* [CG] */ [  -73,  -124,  -159,  -152],
    /* [GC] */ [ -139,   -55,  -152,  -161],
    /* [GU] */ [  -17,   -55,   -32,   -23],
    /* [UG] */ [  -17,   -55,  -180,   -23],
];


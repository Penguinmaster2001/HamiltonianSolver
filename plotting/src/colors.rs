use nalgebra::{
    Matrix3,
    Vector3,
    matrix,
};



pub mod spectrum;



fn linear_to_srgb(x: &mut f32)
{
    if *x > 0.0031308
    {
        *x = 1.055 * (*x).powf(1.0 / 2.4) - 0.055;
    }
    else
    {
        *x *= 12.92;
    }
}



fn srgb_to_linear(x: &mut f32)
{
    if *x > 0.04045
    {
        *x = ((*x + 0.055) / 1.055).powf(2.4);
    }
    else
    {
        *x /= 12.92;
    }
}



#[allow(clippy::excessive_precision)]
pub fn srgb_to_oklab(c: Vector3<f32>) -> Vector3<f32>
{
    const M1: Matrix3<f32> = matrix![
        0.4122214708, 0.5363325363, 0.0514459929;
        0.2119034982, 0.6806995451, 0.1073969566;
        0.0883024619, 0.2817188376, 0.6299787005;
    ];

    const M2: Matrix3<f32> = matrix![
        0.2104542553, 0.7936177850, -0.0040720468;
        1.9779984951, -2.4285922050, 0.4505937099;
        0.0259040371, 0.7827717662, -0.8086757660;
    ];

    let mut c = c;
    c.apply(srgb_to_linear);

    let mut lms = M1 * c;
    lms.apply(|n| {
        *n = n.cbrt();
    });

    M2 * lms
}



#[allow(clippy::excessive_precision)]
pub fn oklab_to_srgb(c: Vector3<f32>) -> Vector3<f32>
{
    const M2_INV: Matrix3<f32> = matrix![
        0.9999999984505198,  0.3963377921737679,  0.2158037580607588;
        1.0000000088817611, -0.1055613423236563, -0.0638541747717059;
        1.0000000546724108, -0.0894841820949658, -1.2914855378640920;
    ];

    const M1_INV: Matrix3<f32> = matrix![
        4.0767416621, -3.3077115913, 0.2309699292;
        -1.2684380046, 2.6097574011, -0.3413193965;
        -0.0041960863, -0.7034186147, 1.7076147010;
    ];

    let mut lms = M2_INV * c;
    lms.apply(|n| {
        *n = *n * *n * *n;
    });

    let mut c = M1_INV * lms;
    c.apply(linear_to_srgb);

    c
}

use hamiltonian_solver::{
    equation::{
        general_relativity::GrHamiltonian,
        schwarzschild::Schwarzschild,
    },
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::{
        euler::HamiltonianEulerIntegrator,
        implicit_midpoint_integrator::ImplicitMidpointIntegrator,
        rk4::HamiltonianRk4Integrator,
    },
};
use nalgebra::{
    Vector4,
    vector,
};
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::{
    NT,
    SeriesParams,
    dt_series,
};
use std::{
    f32::{
        self,
    },
    f64::{
        self,
        consts::TAU,
    },
};



fn schwarzschild_initial_conditions(rs: NT, r0: NT, l: NT, pr0: NT) -> (Vector4<NT>, Vector4<NT>)
{
    let f = 1.0 - rs / r0;

    let h_kin = f * pr0 * pr0 / 2.0 + l * l / (2.0 * r0 * r0);
    let pt_corrected = -(2.0 * (h_kin + 0.5) * f).sqrt();

    let q = vector![0.0, r0, f64::consts::FRAC_PI_2, 0.0];
    let p = vector![pt_corrected, pr0, 0.0, l];

    (q, p)
}



fn main()
{
    let dts = [0.1, 1.0, 2.0, 5.0, 10.0];
    let mut series = vec![];

    let rs = 2.0;
    let (q0, p0) = schwarzschild_initial_conditions(rs, 20.0, 4.0, 0.0);

    let params = SeriesParams {
        initial_value: PhaseState {
            q: q0,
            p: p0,
            t: 0.0,
        },
        end_time: 1_000.0,
        system: GrHamiltonian::new(Schwarzschild::new(rs)),
        num_points: 10_000,
    };

    println!("Params: {params:?}");
    println!("H0 = {}", params.system.hamiltonian(&params.initial_value));

    let cartesian_point = |s: &PhaseState<NT, 4>| {
        if true
        // s.q[1] > 2.0
        {
            let (sin, cos) = s.q[3].sin_cos();
            let point = (s.q[1] * sin, s.q[1] * cos);
            Some(point)
        }
        else
        {
            println!("Under R_s");
            None
        }
    };

    series.append(&mut vec![(
        "R_S".to_string(),
        (0..=100)
            .map(|n| {
                let (sin, cos) = (n as f64 * (TAU / 100.0)).sin_cos();

                (2.0 * cos, 2.0 * sin)
            })
            .collect(),
    )]);

    series.append(&mut dt_series(
        &dts,
        &params,
        &HamiltonianRk4Integrator::new(),
        &cartesian_point,
        "Rk4",
    ));

    series.append(&mut dt_series(
        &dts,
        &params,
        &ImplicitMidpointIntegrator::new(1e-12, 100, HamiltonianEulerIntegrator::new()),
        &cartesian_point,
        "Mid",
    ));

    let spectrum = Spectrum::from_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2),
        vector!(0.0, 1.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2, 0.0),
        vector!(1.0, 0.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, 0.0, f32::consts::FRAC_1_SQRT_2),
    ]);

    println!("Plotting");
    // plotting::plot_multiple(&series, &spectrum, (1.0, 1000.0)).unwrap();
    plotting::plot_multiple(&series, &spectrum, (1.0, 1.0)).unwrap();
}

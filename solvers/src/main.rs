use hamiltonian_solver::{
    equation::{
        general_relativity::GrHamiltonian,
        schwarzschild::Schwarzschild,
    },
    hamiltonian_system::PhaseState,
    integrator::{
        euler::HamiltonianEulerIntegrator,
        implicit_midpoint_integrator::ImplicitMidpointIntegrator,
        rk4::HamiltonianRk4Integrator,
    },
};
use nalgebra::vector;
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



fn main()
{
    let dts = [0.001]; // [0.1, 1.0, 2.0, 5.0, 10.0];
    let mut series = vec![];

    let params = SeriesParams {
        initial_value: PhaseState {
            q: [0.0, 14.0, f64::consts::FRAC_PI_2, 0.0].into(),
            p: vector![-0.95, 0.0, 0.0, 4.0],
            t: 0.0,
        },
        end_time: 1_000.0,
        system: GrHamiltonian::new(Schwarzschild::new(2.0)),
        num_points: 10_000,
    };

    let cartesian_point = |s: &PhaseState<NT, 4>| {
        if s.q[1] > 2.0
        {
            let (sin, cos) = s.q[3].sin_cos();
            let point = (s.q[1] * sin, s.q[1] * cos);
            Some(point)
        }
        else
        {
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
        &ImplicitMidpointIntegrator::new(1e-8, 100_000),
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

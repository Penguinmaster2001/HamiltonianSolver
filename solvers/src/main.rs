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
        gauss_legendre::GaussLegendre4,
        implicit_midpoint_integrator::ImplicitMidpointIntegrator,
        rk2::Rk2Integrator,
        rk4::HamiltonianRk4Integrator,
    },
    solver::SeriesParams,
};
use nalgebra::{
    RealField,
    vector,
};
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::{
    self,
    dt_series,
};
use std::f32::consts::FRAC_1_SQRT_2;



#[allow(unused)]
fn identity<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    _params: &SeriesParams<T, N, H>,
) -> Option<PhaseState<T, N>>
where
    T: Copy,
    H: HamiltonianSystem<T, N>,
{
    Some(*state)
}



#[allow(unused)]
fn cartesian_point<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    _params: &SeriesParams<T, N, H>,
) -> Option<(T, T)>
where
    T: RealField + Copy,
    H: HamiltonianSystem<T, N>,
{
    if true
    {
        let (sin, cos) = state.q[3].sin_cos();
        let point = (state.q[1] * sin, state.q[1] * cos);
        Some(point)
    }
    else
    {
        None
    }
}



#[allow(unused)]
fn flatten<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    params: &SeriesParams<T, N, H>,
) -> Option<String>
where
    T: RealField + Copy,
    H: HamiltonianSystem<T, N>,
{
    if true
    {
        let t = state.t;
        let tau = state.q[0];
        let r = state.q[1];
        let phi = state.q[3];
        let (sin, cos) = state.q[3].sin_cos();
        let x = r * cos;
        let y = r * sin;
        let invariants = params
            .system
            .invariants(state)
            .iter()
            .map(|(_, i)| *i)
            .collect::<Vec<_>>();
        let errors = params
            .system
            .invariants(&params.initial_value)
            .iter()
            .map(|(_, i)| *i)
            .zip(invariants)
            .map(|(i, v)| format!("{},{}", v, analysis::error(i, v)))
            .collect::<Vec<_>>();

        Some(format!(
            "{t},{tau},{r},{phi},{x},{y},{:?}",
            errors.join(",")
        ))
    }
    else
    {
        None
    }
}



type Precision = f64;



fn main()
{
    // let dts = [0.1];
    // let dts = [0.1];
    // let dts = [5.0];
    let dts = [0.05, 0.1, 0.2];
    let mut series = vec![];
    let metric = Schwarzschild::new(2.0);
    let initial_value = PhaseState::trajectory(12.0, 1.1, &metric).unwrap();

    println!("{initial_value:?}");
    let params = SeriesParams {
        initial_value,
        end_time: 10_000_000.0,
        system: GrHamiltonian::new(metric),
        num_points: Some(10_000),
    };

    println!("Params: {params:?}");

    series.append(&mut vec![(
        "R_S".to_string(),
        (0..=100)
            .map(|n| {
                let (sin, cos) = (n as Precision * (Precision::two_pi() / 100.0)).sin_cos();

                (2.0 * cos, 2.0 * sin)
            })
            .collect(),
    )]);

    // series.append(&mut dt_series(
    //     &dts,
    //     &params,
    //     &HamiltonianEulerIntegrator::new(),
    //     &cartesian_point,
    //     "euler",
    // ));

    // series.append(&mut dt_series(
    //     &dts,
    //     &params,
    //     &Rk2Integrator::new(),
    //     &cartesian_point,
    //     "rk2",
    // ));

    series.append(&mut dt_series(
        &dts,
        &params,
        &HamiltonianRk4Integrator::new(),
        &cartesian_point,
        "rk4",
    ));

    // series.append(&mut dt_series(
    //     &dts,
    //     &params,
    //     &ImplicitMidpointIntegrator::new(1e-12, 10, HamiltonianEulerIntegrator::new()),
    //     &cartesian_point,
    //     "midpoint",
    // ));

    series.append(&mut dt_series(
        &dts,
        &params,
        &GaussLegendre4::new(1e-12, 10),
        &cartesian_point,
        "gr4",
    ));

    let spectrum = Spectrum::from_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2),
        vector!(0.0, 1.0, 0.0),
        vector!(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0),
        vector!(1.0, 0.0, 0.0),
        vector!(FRAC_1_SQRT_2, 0.0, FRAC_1_SQRT_2),
    ]);

    println!("Plotting");
    plotting::plot_multiple(&series, &spectrum, (1.0, 1.0)).unwrap();
}

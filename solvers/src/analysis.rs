use hamiltonian_solver::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
    solver::{
        SimParameters,
        SimResult,
        solve,
    },
};
use nalgebra::RealField;



pub fn relative_error<T: RealField + Copy>(expected: T, measured: T) -> T
{
    ((expected - measured) / expected).abs()
}



pub fn root_mean_square<T: RealField + Copy, I: Iterator<Item = T>>(data: I, invariant: T) -> T
{
    let mut count = T::zero();
    let mut acc = T::zero();

    for d in data
    {
        let e = d - invariant;
        acc += e * e;
        count += T::one();
    }

    (acc / count).sqrt()
}



pub type NT = f64;



#[derive(Debug)]
pub struct SeriesParams<T, const N: usize, H: HamiltonianSystem<T, N>>
{
    pub initial_value: PhaseState<T, N>,
    pub end_time: T,
    pub system: H,
    pub num_points: Option<usize>,
}



pub fn dt_series<H, I, G, O>(
    dts: &[NT],
    params: &SeriesParams<NT, 4, H>,
    integrator: &I,
    operation: &G,
    name: &'static str,
) -> Vec<(String, Vec<O>)>
where
    H: HamiltonianSystem<NT, 4>,
    I: HamiltonianIntegrator<NT, 4>,
    G: Fn(&PhaseState<NT, 4>, &SeriesParams<NT, 4, H>) -> Option<O>,
{
    let mut series = vec![];
    for &dt in dts
    {
        let steps = (params.end_time / dt) as usize;

        println!("Starting {dt} {name}");

        let result = solve(
            steps,
            &params.initial_value,
            &SimParameters { time_step: dt },
            integrator,
            &params.system,
        );

        println!("Processing {dt} {name}");

        let points: Vec<O> = if let Some(num_points) = params.num_points
        {
            let skip = (result.state_history.len() / num_points).max(1);
            write_csv(
                &format!("plots/{dt}_{name}.csv"),
                &result,
                &params.system,
                name,
                dt,
                skip,
            );

            result
                .state_history
                .iter()
                .step_by(skip)
                .map_while(|s| operation(s, params))
                .collect()
        }
        else
        {
            result
                .state_history
                .iter()
                .map_while(|s| operation(s, params))
                .collect()
        };

        println!("Done {dt} {name}");

        series.push((format!("{} {}", dt, name), points));
    }


    series
}



pub fn write_csv<T, const N: usize, H>(
    filename: &str,
    result: &SimResult<T, N>,
    system: &H,
    method: &str,
    dt: T,
    skip: usize,
) where
    T: RealField + Copy + std::fmt::Display,
    H: HamiltonianSystem<T, N>,
{
    use std::io::Write;
    let mut f = std::fs::File::create(filename).unwrap();
    writeln!(f, "method,dt,step,tau,r,phi,x,y,H,H_err,p_t,p_phi").unwrap();

    let h0 = system.hamiltonian(&result.state_history[0]);
    let rs = 2.0_f64; // hardcode for now

    for (i, state) in result.state_history.iter().enumerate().step_by(skip)
    {
        let r = state.q[1];
        let phi = state.q[3];
        let x = r * phi.sin();
        let y = r * phi.cos();
        let h = system.hamiltonian(state);

        writeln!(
            f,
            "{},{},{},{},{},{},{},{},{},{},{},{}",
            method,
            dt,
            i,
            state.t,
            r,
            phi,
            x,
            y,
            h,
            h - h0,
            state.p[0],
            state.p[3]
        )
        .unwrap();
    }
}

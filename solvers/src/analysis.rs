use hamiltonian_solver::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
    solver::{
        SeriesParams,
        SimParameters,
        SimResult,
        solve,
    },
};
use nalgebra::RealField;
use std::time::Instant;



pub fn relative_error<T: RealField + Copy>(expected: T, measured: T) -> T
{
    ((expected - measured) / expected).abs()
}



pub fn error<T: RealField>(expected: T, measured: T) -> T
{
    (expected - measured).abs()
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



pub fn dt_series<T: RealField + Copy + Into<f64>, H, I, G, O, const N: usize>(
    dts: &[T],
    params: &SeriesParams<T, N, H>,
    integrator: &I,
    operation: &G,
    name: &'static str,
) -> Vec<(String, Vec<O>)>
where
    H: HamiltonianSystem<T, N>,
    I: HamiltonianIntegrator<T, N>,
    G: Fn(&PhaseState<T, N>, &SeriesParams<T, N, H>) -> Option<O>,
{
    let mut series = vec![];
    for &dt in dts
    {
        let steps = (params.end_time / dt).into() as usize;

        println!("Starting {dt} {name}, {steps} steps");
        let start = Instant::now();

        let result = solve(steps, params, &SimParameters { time_step: dt }, integrator);

        let duration = start.elapsed();
        println!(
            "Finished {dt} {name} in {:?} ({} ms/step)",
            duration,
            duration.as_millis() as f64 / steps as f64
        );
        println!("Processing {dt} {name}");
        write_csv(
            &format!("plots/{dt}_{name}.csv"),
            &result,
            &params.system,
            name,
            dt,
        );

        let points: Vec<O> = result
            .state_history
            .iter()
            .map_while(|s| operation(s, params))
            .collect();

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
) where
    T: RealField + Copy + std::fmt::Display,
    H: HamiltonianSystem<T, N>,
{
    use std::fs::File;
    use std::io::BufWriter;

    let file = File::create(filename).unwrap();
    let mut writer = BufWriter::with_capacity(1024 * 1024, file);

    use std::io::Write;
    writeln!(writer, "method,dt,step,t,tau,r,phi,x,y,H,H_err,p_t,p_phi").unwrap();

    let h0 = system.hamiltonian(&result.state_history[0]);

    for (i, state) in result.state_history.iter().enumerate()
    {
        let r = state.q[1];
        let phi = state.q[3];
        let x = r * phi.sin();
        let y = r * phi.cos();
        let h = system.hamiltonian(state);

        writeln!(
            writer,
            "{},{},{},{},{},{},{},{},{},{},{},{},{}",
            method,
            dt,
            i,
            state.t,
            state.q[0],
            r,
            phi,
            x,
            y,
            h,
            (h - h0).abs(),
            state.p[0],
            state.p[3],
        )
        .unwrap();
    }

    writer.flush().unwrap();
}

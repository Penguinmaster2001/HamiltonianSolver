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

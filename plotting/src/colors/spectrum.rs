use crate::colors::{
    oklab_to_srgb,
    srgb_to_oklab,
};
use nalgebra::Vector3;



pub struct Spectrum
{
    pub colors: Vec<Vector3<f32>>,
}



impl Spectrum
{
    pub fn from_linear_srgb(colors: &[Vector3<f32>]) -> Self
    {
        Self {
            colors: colors.iter().map(|c| srgb_to_oklab(*c)).collect(),
        }
    }



    pub fn sample(&self, t: f32) -> Vector3<f32>
    {
        if t < 0.0
        {
            return *self.colors.first().unwrap_or(&Vector3::zeros());
        }
        else if t > 1.0
        {
            return *self.colors.last().unwrap_or(&Vector3::zeros());
        }

        let mid = (self.colors.len() - 1) as f32 * t;
        let low = mid.floor();
        let high = mid.ceil();

        self.colors[low as usize].lerp(&self.colors[high as usize], mid - low)
    }



    pub fn sample_linear_srgb(&self, t: f32) -> Vector3<f32>
    {
        oklab_to_srgb(self.sample(t))
    }
}

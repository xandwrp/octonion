#![cfg(feature = "bytemuck")]

use octonion::*;

#[test]
fn slices_cast_both_ways_without_copying() {
    let xs = [Octonion::<f32>::basis(1), Octonion::from([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0])];
    let flat: &[f32] = bytemuck::cast_slice(&xs);
    assert_eq!(flat.len(), 16);
    assert_eq!(flat[1], 1.0);
    assert_eq!(&flat[8..], &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
    assert_eq!(flat.as_ptr().cast::<u8>(), xs.as_ptr().cast::<u8>());
    let back: &[Octonion<f32>] = bytemuck::cast_slice(flat);
    assert_eq!(back, &xs);
}

#[test]
fn uneven_buffers_are_refused() {
    let flat = [0.0f64; 12];
    assert!(bytemuck::try_cast_slice::<f64, Octonion<f64>>(&flat).is_err());
    let q: &[Quaternion<f64>] = bytemuck::cast_slice(&flat);
    assert_eq!(q.len(), 3);
}

#[test]
fn every_member_of_the_family_is_pod() {
    let one = Quaternion::<f64>::one();
    let bytes = bytemuck::bytes_of(&one);
    assert_eq!(bytes.len(), 32);
    let s: SplitOctonion<i32> = bytemuck::pod_read_unaligned(bytemuck::bytes_of(&[0i32, 0, 0, 0, 1, 0, 0, 0]));
    assert_eq!(s, SplitOctonion::basis(4));
    let z: Sedenion<f32> = bytemuck::Zeroable::zeroed();
    assert!(z.is_zero());
}

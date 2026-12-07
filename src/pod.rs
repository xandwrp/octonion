#![allow(unsafe_code)]

use bytemuck::{Pod, Zeroable};

use crate::cd::{CD, Sign};

unsafe impl<T: Zeroable, S: Sign> Zeroable for CD<T, S> {}

unsafe impl<T: Pod, S: Sign> Pod for CD<T, S> {}

use core::fmt::{Debug, Display};

use serde::{Deserialize, Serialize};

pub trait Hash:
    Copy
    + Default
    + Display
    + Debug
    + Eq
    + Send
    + Sync
    + 'static
    + Serialize
    + for<'de> Deserialize<'de>
{
    /// Bytes a hash takes in a serialized proof.
    const ENCODED_SIZE: usize = core::mem::size_of::<Self>();
}

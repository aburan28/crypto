//! Error type shared by the kernel.

use std::fmt;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Error(pub String);

impl Error {
    pub fn new(msg: impl Into<String>) -> Error {
        Error(msg.into())
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for Error {}

pub type Res<T> = Result<T, Error>;

/// Run `f`, turning a panic of the exact rational arithmetic (a 128-bit
/// overflow, each named for its operation) into an error that says so. The
/// panic message of a Rust panic on a non-unwinding panic cannot be caught;
/// this kernel only panics through `expect` and `assert`.
pub fn guarded<T>(what: &str, f: impl FnOnce() -> Res<T>) -> Res<Res<T>> {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    std::panic::set_hook(prev);
    match out {
        Ok(v) => Ok(v),
        Err(payload) => {
            let msg = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unnamed".to_string());
            Ok(Err(Error(format!(
                "{what}: exact arithmetic left the 128-bit range ({msg}); the papers use unbounded integers"
            ))))
        }
    }
}

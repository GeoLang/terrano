use thiserror::Error;

#[derive(Debug, Error)]
pub enum Error {
    #[error("dimension mismatch: expected {expected} cells, got {got}")]
    DimensionMismatch { expected: usize, got: usize },

    #[error("format error: {0}")]
    Format(String),

    #[error("invalid input: {0}")]
    InvalidInput(String),

    #[error("unsupported: {0}")]
    Unsupported(String),

    #[error("no solution: {0}")]
    NoSolution(String),

    #[error("rasters have incompatible dimensions")]
    IncompatibleRasters,

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}

impl From<geotiff_reader::Error> for Error {
    fn from(error: geotiff_reader::Error) -> Self {
        match error {
            geotiff_reader::Error::Format(message) => Error::Format(message),
            geotiff_reader::Error::InvalidInput(message) => Error::InvalidInput(message),
            geotiff_reader::Error::Unsupported(message) => Error::Unsupported(message),
            geotiff_reader::Error::Io(error) => Error::Io(error),
        }
    }
}

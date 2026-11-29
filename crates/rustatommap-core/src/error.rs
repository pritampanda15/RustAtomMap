use thiserror::Error;

#[derive(Debug, Error)]
pub enum AtomMapError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("Parse error in {format}: {message}")]
    Parse { format: String, message: String },

    #[error("Invalid input: {0}")]
    InvalidInput(String),

    #[error("No valid atom mapping found between '{ligand_a}' and '{ligand_b}': {reason}")]
    NoMapping {
        ligand_a: String,
        ligand_b: String,
        reason: String,
    },

    #[error("Network construction error: {0}")]
    Network(String),

    #[error("Linear algebra error: {0}")]
    Linalg(String),
}

pub type Result<T> = std::result::Result<T, AtomMapError>;

//! UI-free tools for displaying Taffeta optical systems.

mod camera;
pub mod colour;
pub mod config;
pub mod editing;
pub mod hero;
mod pick;
pub mod preferences;
pub mod presets;
pub mod sources;
mod zmx;

pub use camera::{Camera, CameraView};
pub use pick::{Pick, Picking, SectionPlane};
pub use taffeta_core::Ray;
pub use taffeta_core::{Vec2, Vec3};
pub use taffeta_export::mesh::{Mesh, Vertex, lens_solid, tessellate};
pub use taffeta_export::rays::{RayColor, RayGroup, RayPath, RaySegment, RaySet};
pub use taffeta_export::scene::{Element, Grating, Role, ViewScene, ViewSurface};
pub use zmx::{import_zmx, load_zmx};

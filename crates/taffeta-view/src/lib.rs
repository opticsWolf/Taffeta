//! UI-free tools for displaying Taffeta optical systems.

mod camera;
mod mesh;
pub mod presets;
mod scene;

pub use camera::Camera;
pub use mesh::{Mesh, Vertex, lens_solid, tessellate};
pub use scene::{Element, Grating, Role, ViewScene, ViewSurface};
pub use taffeta_core::{Vec2, Vec3};

struct Camera {
    view_projection: mat4x4<f32>,
    eye: vec4<f32>,
    section: vec4<f32>,
    options: vec4<u32>,
    grid: vec4<f32>,
}

@group(0) @binding(0) var<uniform> camera: Camera;

struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) color: vec3<f32>,
    @location(1) world: vec3<f32>,
}

@vertex
fn vs_main(@location(0) position: vec3<f32>, @location(1) color: vec3<f32>) -> VertexOutput {
    return VertexOutput(camera.view_projection * vec4(position, 1.0), color, position);
}

@fragment
fn fs_ray(input: VertexOutput) -> @location(0) vec4<f32> {
    if camera.options.y != 0u && dot(camera.section, vec4(input.world, 1.0)) > 1e-6 {
        discard;
    }
    return vec4(input.color, 1.0);
}

@fragment
fn fs_main(input: VertexOutput) -> @location(0) vec4<f32> {
    return select(vec4(input.color, 1.0), camera.grid, all(input.color == vec3(0.0)));
}

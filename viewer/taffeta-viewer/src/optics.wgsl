struct Camera {
    view_projection: mat4x4<f32>,
    eye: vec4<f32>,
    section: vec4<f32>,
    options: vec4<u32>,
}

@group(0) @binding(0) var<uniform> camera: Camera;

struct VertexOutput {
    @builtin(position) clip: vec4<f32>,
    @location(0) position: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) color: vec4<f32>,
    @location(3) @interpolate(flat) object: u32,
}

@vertex
fn vs_main(
    @location(0) position: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) color: vec4<f32>,
    @builtin(instance_index) object: u32,
) -> VertexOutput {
    return VertexOutput(camera.view_projection * vec4(position, 1.0), position, normal, color, object);
}

@fragment
fn fs_main(input: VertexOutput) -> @location(0) vec4<f32> {
    if camera.options.y != 0u && dot(camera.section, vec4(input.position, 1.0)) > 0.0 {
        discard;
    }

    let headlight = normalize(camera.eye.xyz - input.position);
    let normal = normalize(input.normal);
    // Flip the normal for back-lit faces. With the light at the eye the
    // Blinn half-vector is also the eye direction.
    let diffuse = abs(dot(normal, headlight));
    let specular = pow(diffuse, 32.0) * 0.22;
    let rim = pow(1.0 - diffuse, 2.0) * 0.22;
    var color = input.color.rgb * (0.25 + 0.70 * diffuse + rim) + vec3(specular);
    var alpha = input.color.a;
    if input.object == camera.options.x {
        color = mix(color, vec3(1.0, 0.55, 0.13), 0.55);
        alpha = min(1.0, alpha + 0.16);
    }
    return vec4(color, alpha);
}

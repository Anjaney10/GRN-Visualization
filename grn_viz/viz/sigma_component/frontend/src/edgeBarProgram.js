import {
  EdgeProgram,
  createEdgeClampedProgram,
  createEdgeCompoundProgram,
} from "sigma/rendering";
import { floatColor } from "sigma/utils";

const FRAGMENT_SHADER_SOURCE = `
precision mediump float;
varying vec4 v_color;
void main(void) {
  gl_FragColor = v_color;
}
`;

// Draws a crisp perpendicular flat T-bar cap at the target node boundary for
// inhibition edges, supporting both normal WebGL rendering and click picking.
const VERTEX_SHADER_SOURCE = `
attribute vec2 a_position;
attribute vec2 a_normal;
attribute float a_radius;
attribute vec2 a_capCoord;

#ifdef PICKING_MODE
attribute vec4 a_id;
#else
attribute vec4 a_color;
#endif

uniform mat3 u_matrix;
uniform float u_sizeRatio;
uniform float u_correctionRatio;
uniform float u_minEdgeThickness;
uniform float u_lengthToThicknessRatio;
uniform float u_widenessToThicknessRatio;

varying vec4 v_color;
const float bias = 255.0 / 254.0;

void main() {
  float normalLength = length(a_normal);
  if (normalLength < 0.000001) {
    gl_Position = vec4(-2.0, -2.0, 0.0, 1.0);
    v_color = vec4(0.0);
    return;
  }

  vec2 unitNormal = a_normal / normalLength;
  // Direction pointing from target back along the incoming edge toward source.
  vec2 backDir = vec2(unitNormal.y, -unitNormal.x);

  float pixelsThickness = max(normalLength / u_sizeRatio, u_minEdgeThickness);
  float webGLThickness = pixelsThickness * u_correctionRatio;
  float webGLNodeRadius = a_radius * 2.0 * u_correctionRatio / u_sizeRatio;
  float barDepth = webGLThickness * u_lengthToThicknessRatio * 2.0;
  float barHalfWidth = webGLThickness * u_widenessToThicknessRatio;

  float along = webGLNodeRadius + a_capCoord.x * barDepth;
  float across = a_capCoord.y * barHalfWidth;
  vec2 delta = backDir * along + unitNormal * across;

  vec2 position = (u_matrix * vec3(a_position + delta, 1.0)).xy;
  gl_Position = vec4(position, 0.0, 1.0);

  #ifdef PICKING_MODE
  v_color = a_id;
  #else
  v_color = a_color;
  #endif
  v_color.a *= bias;
}
`;

const UNIFORMS = [
  "u_matrix",
  "u_sizeRatio",
  "u_correctionRatio",
  "u_minEdgeThickness",
  "u_lengthToThicknessRatio",
  "u_widenessToThicknessRatio",
];

const DEFAULT_BAR_OPTIONS = {
  lengthToThicknessRatio: 0.9,
  widenessToThicknessRatio: 3.6,
};

export function createEdgeBarHeadProgram(inputOptions = {}) {
  const options = { ...DEFAULT_BAR_OPTIONS, ...inputOptions };
  const UNSIGNED_BYTE = WebGLRenderingContext.UNSIGNED_BYTE;
  const FLOAT = WebGLRenderingContext.FLOAT;

  return class EdgeBarHeadProgram extends EdgeProgram {
    getDefinition() {
      return {
        VERTICES: 6,
        VERTEX_SHADER_SOURCE,
        FRAGMENT_SHADER_SOURCE,
        METHOD: WebGLRenderingContext.TRIANGLES,
        UNIFORMS,
        ATTRIBUTES: [
          { name: "a_position", size: 2, type: FLOAT },
          { name: "a_normal", size: 2, type: FLOAT },
          { name: "a_radius", size: 1, type: FLOAT },
          { name: "a_color", size: 4, type: UNSIGNED_BYTE, normalized: true },
          { name: "a_id", size: 4, type: UNSIGNED_BYTE, normalized: true },
        ],
        CONSTANT_ATTRIBUTES: [{ name: "a_capCoord", size: 2, type: FLOAT }],
        CONSTANT_DATA: [
          [0, -1],
          [0, 1],
          [1, 1],
          [0, -1],
          [1, 1],
          [1, -1],
        ],
      };
    }

    processVisibleItem(edgeIndex, startIndex, sourceData, targetData, data) {
      const thickness = data.size || 1;
      const radius = targetData.size || 1;
      const x1 = sourceData.x;
      const y1 = sourceData.y;
      const x2 = targetData.x;
      const y2 = targetData.y;
      const color = floatColor(data.color);

      const dx = x2 - x1;
      const dy = y2 - y1;
      let len = dx * dx + dy * dy;
      let n1 = 0;
      let n2 = 0;
      if (len > 0) {
        len = 1 / Math.sqrt(len);
        n1 = -dy * len * thickness;
        n2 = dx * len * thickness;
      }

      const array = this.array;
      array[startIndex++] = x2;
      array[startIndex++] = y2;
      array[startIndex++] = -n1;
      array[startIndex++] = -n2;
      array[startIndex++] = radius;
      array[startIndex++] = color;
      array[startIndex++] = edgeIndex;
    }

    setUniforms(params, { gl, uniformLocations }) {
      gl.uniformMatrix3fv(uniformLocations.u_matrix, false, params.matrix);
      gl.uniform1f(uniformLocations.u_sizeRatio, params.sizeRatio);
      gl.uniform1f(uniformLocations.u_correctionRatio, params.correctionRatio);
      gl.uniform1f(uniformLocations.u_minEdgeThickness, params.minEdgeThickness);
      gl.uniform1f(uniformLocations.u_lengthToThicknessRatio, options.lengthToThicknessRatio);
      gl.uniform1f(uniformLocations.u_widenessToThicknessRatio, options.widenessToThicknessRatio);
    }
  };
}

export function createEdgeBarProgram(inputOptions = {}) {
  const options = { ...DEFAULT_BAR_OPTIONS, ...inputOptions };
  return createEdgeCompoundProgram([
    createEdgeClampedProgram({ lengthToThicknessRatio: options.lengthToThicknessRatio }),
    createEdgeBarHeadProgram(options),
  ]);
}

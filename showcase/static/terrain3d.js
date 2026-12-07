/* Terrain 3-D view: WebGL2 height mesh with the styled picture as texture, orbit with the mouse. No dependencies.
 * new Terrain3D(canvas).load(heights Float32Array, rows, cols, spacingM, image) ; .setExaggeration(x)
 * Row 0 is north; x east, z south, as in the map pictures. */
(function () {
  'use strict';

  const VS = `#version 300 es
  in vec3 aPos; in vec3 aNormal; in vec2 aUv;
  uniform mat4 uView; uniform mat4 uProj;
  out vec3 vNormal; out vec2 vUv; out float vDepth;
  void main() {
    vNormal = aNormal; vUv = aUv;
    vec4 p = uView * vec4(aPos, 1.0);
    vDepth = -p.z;
    gl_Position = uProj * p;
  }`;
  const FS = `#version 300 es
  precision highp float;
  in vec3 vNormal; in vec2 vUv; in float vDepth;
  uniform sampler2D uTex; uniform vec3 uSun; uniform float uFog;
  out vec4 outColor;
  void main() {
    vec3 n = normalize(vNormal);
    float lambert = max(dot(n, normalize(uSun)), 0.0);
    vec3 base = texture(uTex, vUv).rgb;
    vec3 c = base * (0.72 + 0.42 * lambert);
    float fog = clamp((vDepth - uFog) / (uFog * 2.5), 0.0, 0.55);
    outColor = vec4(mix(c, vec3(0.90, 0.92, 0.93), fog), 1.0);
  }`;

  function compile(gl, type, src) {
    const s = gl.createShader(type);
    gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
    return s;
  }

  // ---- 4x4 matrices (column-major)
  function perspective(fovy, aspect, near, far) {
    const f = 1 / Math.tan(fovy / 2), nf = 1 / (near - far);
    return new Float32Array([f / aspect, 0, 0, 0, 0, f, 0, 0, 0, 0, (far + near) * nf, -1, 0, 0, 2 * far * near * nf, 0]);
  }
  function lookAt(eye, at, up) {
    const z = norm(sub(eye, at)), x = norm(cross(up, z)), y = cross(z, x);
    return new Float32Array([x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0,
      -dot(x, eye), -dot(y, eye), -dot(z, eye), 1]);
  }
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = a => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };

  class Terrain3D {
    constructor(canvas) {
      this.canvas = canvas;
      const gl = canvas.getContext('webgl2', {antialias: true});
      if (!gl) throw Error('WebGL2 is not available in this browser');
      this.gl = gl;
      const prog = gl.createProgram();
      gl.attachShader(prog, compile(gl, gl.VERTEX_SHADER, VS));
      gl.attachShader(prog, compile(gl, gl.FRAGMENT_SHADER, FS));
      gl.linkProgram(prog);
      if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(prog));
      this.prog = prog;
      this.loc = {
        pos: gl.getAttribLocation(prog, 'aPos'), normal: gl.getAttribLocation(prog, 'aNormal'), uv: gl.getAttribLocation(prog, 'aUv'),
        view: gl.getUniformLocation(prog, 'uView'), proj: gl.getUniformLocation(prog, 'uProj'),
        tex: gl.getUniformLocation(prog, 'uTex'), sun: gl.getUniformLocation(prog, 'uSun'), fog: gl.getUniformLocation(prog, 'uFog'),
      };
      this.vao = gl.createVertexArray();
      this.buf = {pos: gl.createBuffer(), normal: gl.createBuffer(), uv: gl.createBuffer(), index: gl.createBuffer()};
      this.texture = gl.createTexture();
      this.exag = 3; this.yaw = -0.6; this.pitch = 0.75; this.dist = 1.45; this.target = [0, 0, 0];
      this.count = 0; this.heights = null;
      this._bindMouse();
      this._resizeObserver = new ResizeObserver(() => this.draw());
      this._resizeObserver.observe(canvas);
    }

    load(heights, rows, cols, spacingM, image) {
      const gl = this.gl;
      this.heights = heights; this.rows = rows; this.cols = cols;
      this.extentM = Math.max(rows, cols) * spacingM;
      this.sx = cols / Math.max(rows, cols); this.sz = rows / Math.max(rows, cols);
      const uv = new Float32Array(rows * cols * 2);
      for (let i = 0, k = 0; i < rows; i++) for (let j = 0; j < cols; j++, k += 2) {
        uv[k] = (j + 0.5) / cols; uv[k + 1] = (i + 0.5) / rows;
      }
      const idx = new Uint32Array((rows - 1) * (cols - 1) * 6);
      for (let i = 0, k = 0; i < rows - 1; i++) for (let j = 0; j < cols - 1; j++) {
        const a = i * cols + j, b = a + 1, c = a + cols, d = c + 1;
        idx[k++] = a; idx[k++] = c; idx[k++] = b; idx[k++] = b; idx[k++] = c; idx[k++] = d;
      }
      this.count = idx.length;
      gl.bindVertexArray(this.vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.buf.uv); gl.bufferData(gl.ARRAY_BUFFER, uv, gl.STATIC_DRAW);
      gl.enableVertexAttribArray(this.loc.uv); gl.vertexAttribPointer(this.loc.uv, 2, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, this.buf.index); gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, idx, gl.STATIC_DRAW);
      gl.bindTexture(gl.TEXTURE_2D, this.texture);
      gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL, false);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGB, gl.RGB, gl.UNSIGNED_BYTE, image);
      gl.generateMipmap(gl.TEXTURE_2D);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
      const ext = gl.getExtension('EXT_texture_filter_anisotropic');
      if (ext) gl.texParameterf(gl.TEXTURE_2D, ext.TEXTURE_MAX_ANISOTROPY_EXT, 8);
      this.target = [0, 0, 0];
      this._geometry();
    }

    setExaggeration(x) { this.exag = x; if (this.heights) this._geometry(); }

    _geometry() {
      const gl = this.gl, {rows, cols, heights} = this;
      const pos = new Float32Array(rows * cols * 3), nrm = new Float32Array(rows * cols * 3);
      const yScale = this.exag / this.extentM;
      for (let i = 0, k = 0; i < rows; i++) for (let j = 0; j < cols; j++, k += 3) {
        pos[k] = ((j + 0.5) / cols - 0.5) * this.sx;
        pos[k + 1] = heights[i * cols + j] * yScale;
        pos[k + 2] = ((i + 0.5) / rows - 0.5) * this.sz;
      }
      const dx = this.sx / cols, dz = this.sz / rows;
      for (let i = 0; i < rows; i++) for (let j = 0; j < cols; j++) {
        const h = (r, c) => pos[(Math.min(rows - 1, Math.max(0, r)) * cols + Math.min(cols - 1, Math.max(0, c))) * 3 + 1];
        const gx = (h(i, j + 1) - h(i, j - 1)) / (2 * dx), gz = (h(i + 1, j) - h(i - 1, j)) / (2 * dz);
        const n = norm([-gx, 1, -gz]), k = (i * cols + j) * 3;
        nrm[k] = n[0]; nrm[k + 1] = n[1]; nrm[k + 2] = n[2];
      }
      gl.bindVertexArray(this.vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.buf.pos); gl.bufferData(gl.ARRAY_BUFFER, pos, gl.DYNAMIC_DRAW);
      gl.enableVertexAttribArray(this.loc.pos); gl.vertexAttribPointer(this.loc.pos, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.buf.normal); gl.bufferData(gl.ARRAY_BUFFER, nrm, gl.DYNAMIC_DRAW);
      gl.enableVertexAttribArray(this.loc.normal); gl.vertexAttribPointer(this.loc.normal, 3, gl.FLOAT, false, 0, 0);
      this.draw();
    }

    draw() {
      if (this._pending) return;
      this._pending = requestAnimationFrame(() => { this._pending = 0; this._draw(); });
    }

    _draw() {
      const gl = this.gl, c = this.canvas;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const w = Math.max(1, Math.round(c.clientWidth * dpr)), h = Math.max(1, Math.round(c.clientHeight * dpr));
      if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
      gl.viewport(0, 0, w, h);
      gl.clearColor(0, 0, 0, 0);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      if (!this.count) return;
      gl.enable(gl.DEPTH_TEST);
      gl.useProgram(this.prog);
      const t = this.target, cp = Math.cos(this.pitch);
      const eye = [t[0] + this.dist * cp * Math.sin(this.yaw), t[1] + this.dist * Math.sin(this.pitch), t[2] + this.dist * cp * Math.cos(this.yaw)];
      gl.uniformMatrix4fv(this.loc.view, false, lookAt(eye, t, [0, 1, 0]));
      gl.uniformMatrix4fv(this.loc.proj, false, perspective(0.75, w / h, 0.005, 20));
      gl.uniform3f(this.loc.sun, -0.55, 0.75, -0.45);
      gl.uniform1f(this.loc.fog, this.dist);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.texture); gl.uniform1i(this.loc.tex, 0);
      gl.bindVertexArray(this.vao);
      gl.drawElements(gl.TRIANGLES, this.count, gl.UNSIGNED_INT, 0);
    }

    _bindMouse() {
      const c = this.canvas;
      let drag = null;
      c.addEventListener('contextmenu', e => e.preventDefault());
      c.addEventListener('pointerdown', e => { drag = {x: e.clientX, y: e.clientY, pan: e.button === 2 || e.shiftKey}; c.setPointerCapture(e.pointerId); c.style.cursor = 'grabbing'; });
      c.addEventListener('pointerup', e => { drag = null; c.releasePointerCapture(e.pointerId); c.style.cursor = ''; });
      c.addEventListener('pointermove', e => {
        if (!drag) return;
        const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
        drag.x = e.clientX; drag.y = e.clientY;
        if (drag.pan) {
          const s = this.dist / c.clientHeight, cy = Math.cos(this.yaw), sy = Math.sin(this.yaw);
          this.target[0] -= (dx * cy + dy * sy) * s;
          this.target[2] -= (-dx * sy + dy * cy) * s;
          this.target[0] = Math.max(-0.6, Math.min(0.6, this.target[0]));
          this.target[2] = Math.max(-0.6, Math.min(0.6, this.target[2]));
        } else {
          this.yaw -= dx * 0.006;
          this.pitch = Math.max(0.12, Math.min(1.5, this.pitch + dy * 0.005));
        }
        this.draw();
      });
      c.addEventListener('wheel', e => {
        e.preventDefault();
        this.dist = Math.max(0.12, Math.min(4, this.dist * Math.exp(e.deltaY * 0.0012)));
        this.draw();
      }, {passive: false});
    }
  }
  window.Terrain3D = Terrain3D;
})();

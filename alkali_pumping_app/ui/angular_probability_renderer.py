"""JavaScript shared by the live AMPS component and standalone HTML export."""

SURFACE_JS = r"""
export default function renderSurface({ data, key, parentElement, setStateValue }) {
  const canvas = parentElement.querySelector("canvas");
  if (!canvas || !data) return;
  const frame = parentElement.querySelector(".surface-view");
  parentElement._controlsResizeObserver?.disconnect();
  const controls = document.querySelector(`.st-key-${data.controls_key}`);
  const ctx = canvas.getContext("2d");
  const width = canvas.width;
  const height = canvas.height;
  // A loaded condition gets its own storage namespace so a previous browser
  // view cannot replace the camera restored from that file.
  const cameraKey = `acc-angular-camera-${key}-${data.camera_revision}`;
  function multiplyQuat(a, b) {
    const [w, x, y, z] = a, [v, i, j, k] = b;
    return [w*v - x*i - y*j - z*k,
            w*i + x*v + y*k - z*j,
            w*j - x*k + y*v + z*i,
            w*k + x*j - y*i + z*v];
  }
  function normalizeQuat(q) {
    const norm = Math.hypot(...q);
    return norm > 1e-12 ? q.map(value => value / norm) : [...data.default_camera.orientation];
  }
  function yawPitchQuat(yaw, pitch) {
    return multiplyQuat([Math.cos(pitch/2), Math.sin(pitch/2), 0, 0],
                        [Math.cos(yaw/2), 0, 0, Math.sin(yaw/2)]);
  }
  const initialCamera = data.standalone && parentElement._camera
    ? parentElement._camera : data.camera;
  let camera = { ...initialCamera, orientation: [...initialCamera.orientation] };
  try {
    const saved = data.standalone ? null : JSON.parse(sessionStorage.getItem(cameraKey) || "null");
    if (saved) {
      camera = { ...camera, ...saved };
      if (!Array.isArray(saved.orientation) && Number.isFinite(saved.yaw) && Number.isFinite(saved.pitch))
        camera.orientation = yawPitchQuat(saved.yaw, saved.pitch);
      camera.orientation = normalizeQuat(camera.orientation);
    }
  } catch (_) { /* Use the server's view. */ }
  const saveCamera = () => {
    if (data.standalone) parentElement._camera = { ...camera };
    else try { sessionStorage.setItem(cameraKey, JSON.stringify(camera)); }
      catch (_) { /* Rendering still works when storage is unavailable. */ }
  };
  const publishCamera = () => setStateValue("camera", {
    orientation: camera.orientation, zoom: camera.zoom,
    panX: camera.panX, panY: camera.panY, viewportHeight: height,
  });
  if (!data.camera_known) publishCamera();
  function rotate(x, y, z) {
    const [w, qx, qy, qz] = camera.orientation;
    const tx = 2 * (qy*z - qz*y), ty = 2 * (qz*x - qx*z), tz = 2 * (qx*y - qy*x);
    return [x + w*tx + qy*tz - qz*ty,
            y + w*ty + qz*tx - qx*tz,
            z + w*tz + qx*ty - qy*tx];
  }
  const nTheta = data.n_theta, nPhi = data.n_phi;
  const vertices = [];
  for (let i = 0; i < nTheta; i++) {
    const theta = Math.PI * i / (nTheta - 1);
    for (let j = 0; j < nPhi; j++) {
      const phi = 2 * Math.PI * j / (nPhi - 1);
      const r = data.radii[i * nPhi + j];
      vertices.push([r * Math.sin(theta) * Math.cos(phi),
                     r * Math.sin(theta) * Math.sin(phi), r * Math.cos(theta), r]);
    }
  }
  // Saturated amber-to-gold surface with a bright, shaped light gradient.
  const palette = [
    [0.00, [210, 95, 0]], [0.35, [245, 135, 0]],
    [0.70, [255, 185, 10]], [1.00, [255, 225, 48]],
  ];
  function color(value, light) {
    const span = data.radius_max - data.radius_min;
    const t = span < 1e-7 ? 0.67 : Math.max(0, Math.min(1, (value - data.radius_min) / span));
    let a = palette[0], b = palette[palette.length - 1];
    for (let i = 1; i < palette.length; i++) {
      if (t <= palette[i][0]) { a = palette[i - 1]; b = palette[i]; break; }
    }
    const fraction = (t - a[0]) / (b[0] - a[0]);
    const rgb = a[1].map((v, i) => Math.round((v + fraction * (b[1][i] - v)) * light));
    return `rgb(${rgb[0]},${rgb[1]},${rgb[2]})`;
  }
  function projectVertices(panX, panY) {
    const scale = 0.43 * Math.min(width, height) * camera.zoom / data.limit;
    return vertices.map(([x, y, z, r]) => {
      const [xr, yd, depth] = rotate(x, y, z);
      return [width / 2 + panX + scale * xr, height / 2 + panY - scale * yd,
              depth, r, xr, yd];
    });
  }
  function draw() {
    ctx.clearRect(0, 0, width, height);
    ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, width, height);
    const scale = 0.43 * Math.min(width, height) * camera.zoom / data.limit;
    const projected = projectVertices(camera.panX, camera.panY);
    const axes = [
      [1, 0, 0, data.radii[Math.round((nTheta - 1) / 2) * nPhi], "#a65050", data.axis_labels[0]],
      [0, 1, 0, data.radii[Math.round((nTheta - 1) / 2) * nPhi + Math.round((nPhi - 1) / 4)], "#56834d", data.axis_labels[1]],
      [0, 0, 1, data.radii[0], "#4d69a5", data.axis_labels[2]],
    ];
    const triangles = [];
    for (let i = 0; i < nTheta - 1; i++) {
      for (let j = 0; j < nPhi - 1; j++) {
        const a = i * nPhi + j, b = a + 1, c = a + nPhi, d = c + 1;
        triangles.push([a, b, c], [b, d, c]);
      }
    }
    triangles.sort((first, second) =>
      (projected[first[0]][2] + projected[first[1]][2] + projected[first[2]][2]) -
      (projected[second[0]][2] + projected[second[1]][2] + projected[second[2]][2]));
    // Clip each projected axis ray against the actual triangle depths. An axis
    // can pass behind the surface even when its direction faces the viewer.
    function visibleAxisIntervals(start, tip, startDepth, tipDepth) {
      const hidden = [];
      const dx = tip[0] - start[0], dy = tip[1] - start[1];
      for (const ids of triangles) {
        const [a, b, c] = ids.map(i => projected[i]);
        const abx = b[0] - a[0], aby = b[1] - a[1];
        const acx = c[0] - a[0], acy = c[1] - a[1];
        const determinant = abx * acy - aby * acx;
        if (Math.abs(determinant) < 1e-10) continue;
        const barycentric = (px, py) => {
          const vx = px - a[0], vy = py - a[1];
          const wb = (vx * acy - vy * acx) / determinant;
          const wc = (abx * vy - aby * vx) / determinant;
          return [1 - wb - wc, wb, wc];
        };
        const first = barycentric(start[0], start[1]);
        const last = barycentric(tip[0], tip[1]);
        let lower = 0, upper = 1;
        for (let i = 0; i < 3; i++) {
          const slope = last[i] - first[i];
          if (Math.abs(slope) < 1e-12) {
            if (first[i] < -1e-8) { upper = -1; break; }
          } else if (slope > 0) lower = Math.max(lower, (-1e-8 - first[i]) / slope);
          else upper = Math.min(upper, (-1e-8 - first[i]) / slope);
        }
        if (upper <= lower) continue;
        const surfaceStart = first[0] * a[2] + first[1] * b[2] + first[2] * c[2];
        const surfaceTip = last[0] * a[2] + last[1] * b[2] + last[2] * c[2];
        const difference = surfaceStart - startDepth;
        const slope = surfaceTip - tipDepth - difference;
        const epsilon = 1e-6 * data.limit;
        if (Math.abs(slope) < 1e-12) {
          if (difference <= epsilon) continue;
        } else if (slope > 0) lower = Math.max(lower, (epsilon - difference) / slope);
        else upper = Math.min(upper, (epsilon - difference) / slope);
        if (upper > lower) hidden.push([lower, upper]);
      }
      hidden.sort((a, b) => a[0] - b[0]);
      const visible = [];
      let cursor = 0;
      for (const [lower, upper] of hidden) {
        if (lower > cursor) visible.push([cursor, lower]);
        cursor = Math.max(cursor, upper);
      }
      if (cursor < 1) visible.push([cursor, 1]);
      return visible;
    }
    for (const ids of triangles) {
      const p = ids.map(i => projected[i]);
      const radius = (p[0][3] + p[1][3] + p[2][3]) / 3;
      const cx = (p[0][4] + p[1][4] + p[2][4]) / 3;
      const cy = (p[0][5] + p[1][5] + p[2][5]) / 3;
      const cz = (p[0][2] + p[1][2] + p[2][2]) / 3;
      const norm = Math.hypot(cx, cy, cz) || 1;
      const light = 0.74 + 0.32 * Math.max(0, (0.20 * cx - 0.55 * cy + 0.81 * cz) / norm);
      ctx.fillStyle = color(radius, light);
      ctx.beginPath(); ctx.moveTo(p[0][0], p[0][1]);
      ctx.lineTo(p[1][0], p[1][1]); ctx.lineTo(p[2][0], p[2][1]);
      ctx.closePath(); ctx.fill();
    }
    for (const [x, y, z, radius, stroke, label] of axes) {
      const [xr, yd, depth] = rotate(x, y, z);
      const start = [width / 2 + camera.panX + radius * scale * xr,
                     height / 2 + camera.panY - radius * scale * yd];
      const tip = [width / 2 + camera.panX + 1.16 * data.limit * scale * xr,
                   height / 2 + camera.panY - 1.16 * data.limit * scale * yd];
      const visible = visibleAxisIntervals(start, tip, radius * depth,
                                           1.16 * data.limit * depth);
      const dx = tip[0] - start[0], dy = tip[1] - start[1];
      ctx.strokeStyle = stroke; ctx.fillStyle = stroke; ctx.lineWidth = 2.5;
      for (const [lower, upper] of visible) {
        ctx.beginPath();
        ctx.moveTo(start[0] + lower * dx, start[1] + lower * dy);
        ctx.lineTo(start[0] + upper * dx, start[1] + upper * dy);
        ctx.stroke();
      }
      if (visible.length && visible[0][0] < 1e-8 &&
          visible[0][1] * Math.hypot(dx, dy) > 3) {
        ctx.beginPath(); ctx.arc(start[0], start[1], 3, 0, 2 * Math.PI); ctx.fill();
      }
      if (!visible.length || visible[visible.length - 1][1] < 1 - 1e-8) continue;
      const angle = Math.atan2(dy, dx);
      ctx.beginPath(); ctx.moveTo(tip[0], tip[1]);
      ctx.lineTo(tip[0] - 9 * Math.cos(angle - 0.45), tip[1] - 9 * Math.sin(angle - 0.45));
      ctx.lineTo(tip[0] - 9 * Math.cos(angle + 0.45), tip[1] - 9 * Math.sin(angle + 0.45));
      ctx.closePath(); ctx.fill();
      ctx.font = "bold 32px sans-serif";
      const labelX = tip[0] + 8 * xr + 4, labelY = tip[1] - 8 * yd - 4;
      const labelWidth = ctx.measureText(label).width;
      ctx.fillText(label,
        Math.max(6, Math.min(width - labelWidth - 6, labelX)),
        Math.max(36, Math.min(height - 8, labelY)));
    }
  }
  canvas.onpointerdown = event => {
    event.preventDefault();
    const mode = event.ctrlKey || event.button === 1 ? "pan" : event.shiftKey ? "roll" : "rotate";
    canvas.style.cursor = mode === "pan" ? "move" : "grabbing";
    parentElement._drag = {
      mode, lastX: event.clientX, lastY: event.clientY,
    };
    canvas.setPointerCapture(event.pointerId);
  };
  canvas.onpointermove = event => {
    const drag = parentElement._drag;
    if (!drag) return;
    if (drag.mode === "pan") {
      const scale = width / canvas.getBoundingClientRect().width;
      camera.panX += (event.clientX - drag.lastX) * scale;
      camera.panY += (event.clientY - drag.lastY) * scale;
    } else {
      const rect = canvas.getBoundingClientRect();
      const dx = event.clientX - drag.lastX;
      const dy = event.clientY - drag.lastY;
      // Incremental screen-axis rotations have no pitch limit. A drag across
      // one canvas height turns the surface through a full 2π radians.
      const radiansPerPixel = 2 * Math.PI / rect.height;
      if (drag.mode === "roll") {
        const roll = dx * radiansPerPixel;
        const rollQuat = [Math.cos(roll/2), 0, 0, Math.sin(roll/2)];
        camera.orientation = normalizeQuat(multiplyQuat(rollQuat, camera.orientation));
      } else {
        const pitch = dy * radiansPerPixel;
        const yaw = dx * radiansPerPixel;
        const pitchQuat = [Math.cos(pitch/2), Math.sin(pitch/2), 0, 0];
        const yawQuat = [Math.cos(yaw/2), 0, Math.sin(yaw/2), 0];
        camera.orientation = normalizeQuat(multiplyQuat(
          yawQuat, multiplyQuat(pitchQuat, camera.orientation)));
      }
    }
    drag.lastX = event.clientX; drag.lastY = event.clientY;
    saveCamera(); draw();
  };
  canvas.onpointerup = canvas.onpointercancel = canvas.onlostpointercapture = () => {
    if (parentElement._drag) publishCamera();
    parentElement._drag = null; canvas.style.cursor = "grab";
  };
  canvas.oncontextmenu = event => event.preventDefault();
  canvas.onwheel = event => {
    event.preventDefault();
    camera.zoom = Math.max(0.5, Math.min(2.5, camera.zoom * Math.exp(-event.deltaY * 0.001)));
    saveCamera(); draw();
    clearTimeout(parentElement._cameraPublishTimer);
    parentElement._cameraPublishTimer = setTimeout(publishCamera, 180);
  };
  canvas.ondblclick = event => {
    event.preventDefault();
    // Recenter the current rotated and zoomed surface, not the default camera.
    const projected = projectVertices(0, 0);
    const xs = projected.map(point => point[0]);
    const ys = projected.map(point => point[1]);
    camera.panX = width / 2 - (Math.min(...xs) + Math.max(...xs)) / 2;
    camera.panY = height / 2 - (Math.min(...ys) + Math.max(...ys)) / 2;
    saveCamera(); draw();
    publishCamera();
  };
  function matchControlsHeight() {
    if (!controls) return;
    const measuredHeight = Math.ceil(controls.getBoundingClientRect().height);
    if (measuredHeight <= 0) return;
    frame.style.height = `${measuredHeight}px`;
    const plotWidth = Math.floor(Math.min(measuredHeight * 4 / 3,
                                          frame.getBoundingClientRect().width));
    if (plotWidth <= 0) return;
    canvas.style.width = `${plotWidth}px`;
    canvas.style.height = `${plotWidth * 3 / 4}px`;
    if (camera.viewportHeight !== height) {
      camera.viewportHeight = height;
      saveCamera();
      publishCamera();
    }
    draw();
  }
  if (controls) {
    parentElement._controlsResizeObserver = new ResizeObserver(matchControlsHeight);
    parentElement._controlsResizeObserver.observe(controls);
    parentElement._controlsResizeObserver.observe(frame);
    matchControlsHeight();
  } else draw();
}
"""

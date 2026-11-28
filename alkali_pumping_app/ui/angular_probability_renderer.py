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
  // Amber-to-gold surface with a warm lit face and a darker underside.
  const palette = [
    [0.00, [176, 83, 8]], [0.35, [229, 119, 5]],
    [0.70, [255, 171, 14]], [1.00, [255, 211, 43]],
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
    for (const ids of triangles) {
      const p = ids.map(i => projected[i]);
      const radius = (p[0][3] + p[1][3] + p[2][3]) / 3;
      const cx = (p[0][4] + p[1][4] + p[2][4]) / 3;
      const cy = (p[0][5] + p[1][5] + p[2][5]) / 3;
      const cz = (p[0][2] + p[1][2] + p[2][2]) / 3;
      const norm = Math.hypot(cx, cy, cz) || 1;
      const light = 0.54 + 0.48 * Math.max(0, (0.20 * cx - 0.55 * cy + 0.81 * cz) / norm);
      ctx.fillStyle = color(radius, light);
      ctx.beginPath(); ctx.moveTo(p[0][0], p[0][1]);
      ctx.lineTo(p[1][0], p[1][1]); ctx.lineTo(p[2][0], p[2][1]);
      ctx.closePath(); ctx.fill();
    }
    // Front-facing latitude and longitude curves give the surface a quiet
    // Mathematica-like mesh without showing hidden lines through the body.
    ctx.strokeStyle = "rgba(105, 65, 12, 0.24)"; ctx.lineWidth = 0.7;
    for (let i = 5; i < nTheta - 1; i += 5) {
      ctx.beginPath(); let visible = false;
      for (let j = 0; j < nPhi; j++) {
        const p = projected[i * nPhi + j];
        if (p[2] > 0) {
          if (visible) ctx.lineTo(p[0], p[1]); else ctx.moveTo(p[0], p[1]);
          visible = true;
        } else visible = false;
      }
      ctx.stroke();
    }
    for (let j = 0; j < nPhi; j += 10) {
      ctx.beginPath(); let visible = false;
      for (let i = 0; i < nTheta; i++) {
        const p = projected[i * nPhi + j];
        if (p[2] > 0) {
          if (visible) ctx.lineTo(p[0], p[1]); else ctx.moveTo(p[0], p[1]);
          visible = true;
        } else visible = false;
      }
      ctx.stroke();
    }
    // Each positive axis starts where its ray exits the probability surface.
    // Keeping the shaft outside the body makes the arrows appear attached.
    const axes = [
      [1, 0, 0, data.radii[Math.round((nTheta - 1) / 2) * nPhi], "#a65050", data.axis_labels[0]],
      [0, 1, 0, data.radii[Math.round((nTheta - 1) / 2) * nPhi + Math.round((nPhi - 1) / 4)], "#56834d", data.axis_labels[1]],
      [0, 0, 1, data.radii[0], "#4d69a5", data.axis_labels[2]],
    ];
    for (const [x, y, z, radius, stroke, label] of axes) {
      const [xr, yd] = rotate(x, y, z);
      const x0 = width / 2 + camera.panX + radius * scale * xr;
      const y0 = height / 2 + camera.panY - radius * scale * yd;
      const x1 = width / 2 + camera.panX + 1.16 * data.limit * scale * xr;
      const y1 = height / 2 + camera.panY - 1.16 * data.limit * scale * yd;
      const angle = Math.atan2(y1 - y0, x1 - x0);
      ctx.strokeStyle = stroke; ctx.fillStyle = stroke; ctx.lineWidth = 2.5;
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
      ctx.beginPath(); ctx.arc(x0, y0, 3, 0, 2 * Math.PI); ctx.fill();
      ctx.beginPath(); ctx.moveTo(x1, y1);
      ctx.lineTo(x1 - 9 * Math.cos(angle - 0.45), y1 - 9 * Math.sin(angle - 0.45));
      ctx.lineTo(x1 - 9 * Math.cos(angle + 0.45), y1 - 9 * Math.sin(angle + 0.45));
      ctx.closePath(); ctx.fill();
      ctx.font = "bold 32px sans-serif";
      const labelX = x1 + 8 * xr + 4, labelY = y1 - 8 * yd - 4;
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
    const side = Math.floor(Math.min(measuredHeight, frame.getBoundingClientRect().width));
    if (side <= 0) return;
    canvas.style.width = `${side}px`;
    canvas.style.height = `${side}px`;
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

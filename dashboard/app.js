import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const CELL_COLORS_BY_FACES = {
  12: 0x38bdf8, // Z12 dodecahedra (cyan-blue)
  13: 0xa78bfa, // Z13 (violet)
  14: 0x34d399, // Z14 tetrakaidecahedra (emerald)
  15: 0xfbbf24, // Z15 (amber)
  16: 0xfb7185, // Z16 (coral-rose)
};
const FALLBACK_PALETTE = [0x38bdf8, 0x34d399, 0xfbbf24, 0xfb7185, 0xa78bfa, 0x2dd4bf, 0xf97316, 0x60a5fa];

function colorForCell(cell, idx) {
  const f = cell.foam_face_count;
  if (CELL_COLORS_BY_FACES[f] !== undefined) {
    // Subtle tint variation per cell id so adjacent identical-type cells remain legible
    const base = new THREE.Color(CELL_COLORS_BY_FACES[f]);
    const hsl = {};
    base.getHSL(hsl);
    const shift = ((idx % 4) - 1.5) * 0.025;
    base.setHSL((hsl.h + shift + 1) % 1, hsl.s, Math.min(0.68, Math.max(0.42, hsl.l + shift * 0.5)));
    return base.getHex();
  }
  return FALLBACK_PALETTE[idx % FALLBACK_PALETTE.length];
}

class FoamViewport {
  constructor(mountEl, onCellClick) {
    this.mountEl = mountEl;
    this.onCellClick = onCellClick;
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(42, 1, 0.01, 100);
    this.camera.position.set(2.4, 1.9, 2.6);

    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.renderer.toneMapping = THREE.ACESFilmicToneMapping;
    this.renderer.toneMappingExposure = 1.12;
    mountEl.appendChild(this.renderer.domElement);

    this.controls = new OrbitControls(this.camera, this.renderer.domElement);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.08;

    // Crisp studio lighting for curved minimal-surface soap films
    this.scene.add(new THREE.AmbientLight(0xdbeafe, 0.68));
    const key = new THREE.DirectionalLight(0xffffff, 1.15);
    key.position.set(4, 6, 5);
    this.scene.add(key);
    const fill = new THREE.DirectionalLight(0x93c5fd, 0.55);
    fill.position.set(-5, -2, -4);
    this.scene.add(fill);
    const rim = new THREE.DirectionalLight(0x6ee7b7, 0.35);
    rim.position.set(0, -5, 4);
    this.scene.add(rim);

    this.rootGroup = new THREE.Group();
    this.scene.add(this.rootGroup);
    this.bboxGroup = new THREE.Group();
    this.scene.add(this.bboxGroup);

    this.cellMeshes = [];
    this.currentData = null;
    this.selectedCellId = null;
    this.explodeAmount = 0;
    this.opacity = 0.88;
    this.wireframe = false;

    this.raycaster = new THREE.Raycaster();
    this.pointer = new THREE.Vector2();
    this._downPos = null;

    this.renderer.domElement.addEventListener('pointerdown', (e) => {
      this._downPos = { x: e.clientX, y: e.clientY };
    });
    this.renderer.domElement.addEventListener('pointerup', (e) => {
      if (!this._downPos || !this.onCellClick) return;
      const dx = e.clientX - this._downPos.x;
      const dy = e.clientY - this._downPos.y;
      if (Math.hypot(dx, dy) > 5) return;
      const rect = this.renderer.domElement.getBoundingClientRect();
      this.pointer.x = ((e.clientX - rect.left) / rect.width) * 2 - 1;
      this.pointer.y = -((e.clientY - rect.top) / rect.height) * 2 + 1;
      this.raycaster.setFromCamera(this.pointer, this.camera);
      const visible = this.cellMeshes.filter((m) => m.visible);
      const hits = this.raycaster.intersectObjects(visible, false);
      if (hits.length > 0) {
        const cid = hits[0].object.userData.cellId;
        this.onCellClick(cid);
      }
    });

    this.resize();
  }

  resize() {
    const w = this.mountEl.clientWidth || 400;
    const h = this.mountEl.clientHeight || 400;
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
    this.renderer.setSize(w, h, false);
  }

  clear() {
    for (const m of this.cellMeshes) {
      m.geometry.dispose();
      m.material.dispose();
      if (m.userData.edgeLine) {
        m.userData.edgeLine.geometry.dispose();
        m.userData.edgeLine.material.dispose();
      }
    }
    this.cellMeshes = [];
    this.rootGroup.clear();
    this.bboxGroup.clear();
  }

  loadMeshData(meshData) {
    this.clear();
    this.currentData = meshData;
    this.selectedCellId = null;
    if (!meshData || !meshData.cells) return;

    const P = meshData.meta.periods;
    const p0 = new THREE.Vector3(...P[0]);
    const p1 = new THREE.Vector3(...P[1]);
    const p2 = new THREE.Vector3(...P[2]);
    const center = new THREE.Vector3().add(p0).add(p1).add(p2).multiplyScalar(0.5);
    const scale = 1.6 / Math.max(p0.length(), p1.length(), p2.length());

    // Build torus fundamental-domain wireframe box
    const corners = [
      new THREE.Vector3(0, 0, 0),
      p0.clone(),
      p1.clone(),
      p2.clone(),
      p0.clone().add(p1),
      p0.clone().add(p2),
      p1.clone().add(p2),
      p0.clone().add(p1).add(p2),
    ].map((v) => v.sub(center).multiplyScalar(scale));
    const edgePairs = [
      [0, 1], [0, 2], [0, 3], [1, 4], [1, 5], [2, 4], [2, 6], [3, 5], [3, 6], [4, 7], [5, 7], [6, 7],
    ];
    const boxPos = [];
    for (const [a, b] of edgePairs) {
      boxPos.push(corners[a].x, corners[a].y, corners[a].z, corners[b].x, corners[b].y, corners[b].z);
    }
    const boxGeo = new THREE.BufferGeometry();
    boxGeo.setAttribute('position', new THREE.Float32BufferAttribute(boxPos, 3));
    const boxLines = new THREE.LineSegments(
      boxGeo,
      new THREE.LineBasicMaterial({ color: 0x475569, transparent: true, opacity: 0.65 })
    );
    this.bboxGroup.add(boxLines);

    // Build individual cell meshes
    meshData.cells.forEach((cell, idx) => {
      const geo = new THREE.BufferGeometry();
      const flatVerts = new Float32Array(cell.vertices.length * 3);
      for (let i = 0; i < cell.vertices.length; i++) {
        const v = cell.vertices[i];
        flatVerts[3 * i] = (v[0] - center.x) * scale;
        flatVerts[3 * i + 1] = (v[1] - center.y) * scale;
        flatVerts[3 * i + 2] = (v[2] - center.z) * scale;
      }
      const indices = [];
      for (const t of cell.triangles) indices.push(t[0], t[1], t[2]);
      geo.setAttribute('position', new THREE.BufferAttribute(flatVerts, 3));
      geo.setIndex(indices);
      geo.computeVertexNormals();

      const colHex = colorForCell(cell, idx);
      const mat = new THREE.MeshPhysicalMaterial({
        color: colHex,
        roughness: 0.25,
        metalness: 0.05,
        clearcoat: 0.55,
        clearcoatRoughness: 0.2,
        transparent: this.opacity < 0.99,
        opacity: this.opacity,
        side: THREE.DoubleSide,
        wireframe: this.wireframe,
      });

      const mesh = new THREE.Mesh(geo, mat);
      const cVec = new THREE.Vector3(...cell.centroid).sub(center).multiplyScalar(scale);
      const explodeDir = cVec.lengthSq() > 1e-6 ? cVec.clone().normalize() : new THREE.Vector3(0, 1, 0);

      // Feature edges (Plateau borders!) via EdgesGeometry threshold=16 deg
      const edgesGeo = new THREE.EdgesGeometry(geo, 16);
      const edgeLine = new THREE.LineSegments(
        edgesGeo,
        new THREE.LineBasicMaterial({ color: 0x0f172a, transparent: true, opacity: 0.72 })
      );
      mesh.add(edgeLine);

      mesh.userData = {
        cellId: cell.id,
        cellMeta: cell,
        explodeDir,
        baseColor: colHex,
        edgeLine,
      };
      this.rootGroup.add(mesh);
      this.cellMeshes.push(mesh);
    });

    this.applyVisualState();
  }

  applyVisualState() {
    for (const m of this.cellMeshes) {
      const isolated = this.selectedCellId !== null;
      const isSelected = m.userData.cellId === this.selectedCellId;
      m.visible = !isolated || isSelected;
      m.position.copy(m.userData.explodeDir).multiplyScalar(isolated ? 0 : this.explodeAmount * 0.65);
      m.material.opacity = isolated ? 0.95 : this.opacity;
      m.material.transparent = m.material.opacity < 0.99;
      m.material.wireframe = this.wireframe;
      m.material.needsUpdate = true;
    }
  }

  resetCamera() {
    this.camera.position.set(2.4, 1.9, 2.6);
    this.controls.target.set(0, 0, 0);
    this.controls.update();
  }

  render() {
    this.controls.update();
    this.renderer.render(this.scene, this.camera);
  }
}

// --- Client-side Binary STL & OBJ Exporters (Zero server dependency) ---
function exportBinarySTL(meshData, selectedCellId, filename) {
  const cells = selectedCellId !== null
    ? meshData.cells.filter((c) => c.id === selectedCellId)
    : meshData.cells;
  let totalTris = 0;
  for (const c of cells) totalTris += c.triangles.length;

  const buf = new ArrayBuffer(84 + totalTris * 50);
  const view = new DataView(buf);
  const header = 'PROJECT KELVIN VERIFIED 3D FOAM EXPORT';
  for (let i = 0; i < header.length; i++) view.setUint8(i, header.charCodeAt(i));
  view.setUint32(80, totalTris, true);

  let offset = 84;
  const v0 = new THREE.Vector3(), v1 = new THREE.Vector3(), v2 = new THREE.Vector3();
  const e1 = new THREE.Vector3(), e2 = new THREE.Vector3(), n = new THREE.Vector3();

  for (const c of cells) {
    for (const [a, b, d] of c.triangles) {
      v0.fromArray(c.vertices[a]);
      v1.fromArray(c.vertices[b]);
      v2.fromArray(c.vertices[d]);
      e1.subVectors(v1, v0);
      e2.subVectors(v2, v0);
      n.crossVectors(e1, e2).normalize();
      view.setFloat32(offset, n.x, true); offset += 4;
      view.setFloat32(offset, n.y, true); offset += 4;
      view.setFloat32(offset, n.z, true); offset += 4;
      for (const p of [v0, v1, v2]) {
        view.setFloat32(offset, p.x, true); offset += 4;
        view.setFloat32(offset, p.y, true); offset += 4;
        view.setFloat32(offset, p.z, true); offset += 4;
      }
      view.setUint16(offset, 0, true); offset += 2;
    }
  }
  triggerDownload(new Blob([buf], { type: 'application/octet-stream' }), filename);
}

function exportOBJ(meshData, selectedCellId, filename) {
  const cells = selectedCellId !== null
    ? meshData.cells.filter((c) => c.id === selectedCellId)
    : meshData.cells;
  const lines = ['# PROJECT KELVIN 3D Foam Export'];
  let vOffset = 1;
  for (const c of cells) {
    lines.push(`o cell_${c.id}_F${c.foam_face_count}`);
    for (const v of c.vertices) lines.push(`v ${v[0]} ${v[1]} ${v[2]}`);
    for (const [a, b, d] of c.triangles) {
      lines.push(`f ${a + vOffset} ${b + vOffset} ${d + vOffset}`);
    }
    vOffset += c.vertices.length;
  }
  triggerDownload(new Blob([lines.join('\n')], { type: 'text/plain' }), filename);
}

function triggerDownload(blob, filename) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// --- SVG Scientific Charts ---
function renderConvergenceChart(container, struct) {
  if (!struct || (!struct.convergence_m1 && !struct.convergence_m2)) {
    container.innerHTML = '<p class="hint">No multi-level convergence data for this structure.</p>';
    return;
  }
  const m1 = struct.convergence_m1 || [];
  const m2 = struct.convergence_m2 || [];
  const allPts = [...m1, ...m2].filter((p) => p.S_cell != null);
  const minS = Math.min(...allPts.map((p) => p.S_cell));
  const maxS = Math.max(...allPts.map((p) => p.S_cell));
  const padY = Math.max((maxS - minS) * 0.12, 1e-6);
  const yLo = minS - padY, yHi = maxS + padY;
  const maxLvl = Math.max(...allPts.map((p) => p.level), 1);

  const W = 520, H = 220, L = 76, R = 18, T = 16, B = 34;
  const xPos = (lvl) => L + (lvl / maxLvl) * (W - L - R);
  const yPos = (s) => T + ((yHi - s) / (yHi - yLo)) * (H - T - B);

  const pathFor = (arr) => arr.map((p, i) => `${i === 0 ? 'M' : 'L'}${xPos(p.level).toFixed(1)},${yPos(p.S_cell).toFixed(1)}`).join(' ');

  let ticks = '';
  for (let i = 0; i <= 4; i++) {
    const val = yLo + (i / 4) * (yHi - yLo);
    const y = yPos(val);
    ticks += `<line x1="${L}" y1="${y}" x2="${W - R}" y2="${y}" stroke="#253047" stroke-dasharray="3 3"/>`;
    ticks += `<text x="${L - 6}" y="${y + 3}" fill="#8ea0be" font-size="10" text-anchor="end" font-family="monospace">${val.toFixed(6)}</text>`;
  }
  for (let lvl = 0; lvl <= maxLvl; lvl++) {
    const x = xPos(lvl);
    ticks += `<text x="${x}" y="${H - 12}" fill="#8ea0be" font-size="10" text-anchor="middle" font-family="monospace">r=${lvl}</text>`;
  }

  const dots = (arr, color) => arr.map((p) =>
    `<circle cx="${xPos(p.level)}" cy="${yPos(p.S_cell)}" r="4" fill="${color}"><title>r=${p.level}, F=${p.facets}, S=${p.S_cell.toFixed(9)}</title></circle>`
  ).join('');

  container.innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="220">
      ${ticks}
      ${m1.length ? `<path d="${pathFor(m1)}" fill="none" stroke="#38bdf8" stroke-width="2.2"/>${dots(m1, '#38bdf8')}` : ''}
      ${m2.length ? `<path d="${pathFor(m2)}" fill="none" stroke="#34d399" stroke-width="2.2"/>${dots(m2, '#34d399')}` : ''}
      <g transform="translate(${W - 185}, ${T + 8})">
        <rect x="0" y="0" width="166" height="40" rx="5" fill="#0b0f17" fill-opacity="0.85" stroke="#253047"/>
        <circle cx="12" cy="13" r="3.5" fill="#38bdf8"/><text x="22" y="16" fill="#e6edf7" font-size="10" font-family="monospace">M1 Linear (UB)</text>
        <circle cx="12" cy="29" r="3.5" fill="#34d399"/><text x="22" y="32" fill="#e6edf7" font-size="10" font-family="monospace">M2 Quadratic</text>
      </g>
    </svg>`;
}

function renderLandscapeChart(container, manifest, activeId) {
  const items = [];
  for (const r of manifest.literature_refs || []) {
    items.push({ name: r.name, S_cell: r.S_cell, kind: 'lit' });
  }
  for (const s of manifest.structures || []) {
    if (s.category === 'candidate' && s.S_cell != null) {
      items.push({ name: s.name, S_cell: s.S_cell, kind: s.opus_verified ? 'cand_v' : 'cand', id: s.id });
    }
  }
  items.sort((a, b) => a.S_cell - b.S_cell);

  const W = 520, H = 220, L = 88, R = 52, T = 12, B = 24;
  const minS = Math.min(5.280, ...items.map((x) => x.S_cell)) - 0.002;
  const maxS = Math.max(...items.map((x) => x.S_cell)) + 0.003;
  const xPos = (s) => L + ((s - minS) / (maxS - minS)) * (W - L - R);
  const rowH = (H - T - B) / Math.max(items.length, 1);

  const wpS = manifest.kpi.wp_baseline_S_cell || 5.288339;
  const kS = manifest.kpi.kelvin_baseline_S_cell || 5.306276;

  let bars = '';
  items.forEach((it, i) => {
    const y = T + i * rowH + 2;
    const h = Math.max(rowH - 4, 6);
    const x = xPos(it.S_cell);
    const color = it.kind === 'cand_v' ? '#34d399' : it.kind === 'cand' ? '#fbbf24' :
      it.name.includes('WP') ? '#38bdf8' : it.name.includes('Kelvin') ? '#a78bfa' : '#475569';
    bars += `<text x="${L - 6}" y="${y + h * 0.78}" fill="#cbd5e1" font-size="9.5" text-anchor="end" font-family="monospace">${it.name}</text>`;
    bars += `<rect x="${L}" y="${y}" width="${Math.max(2, x - L).toFixed(1)}" height="${h.toFixed(1)}" rx="2" fill="${color}" fill-opacity="0.82"/>`;
    bars += `<text x="${x + 4}" y="${y + h * 0.78}" fill="#8ea0be" font-size="9" font-family="monospace">${it.S_cell.toFixed(5)}</text>`;
  });

  const wpX = xPos(wpS).toFixed(1);
  const kX = xPos(kS).toFixed(1);

  container.innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="220">
      <line x1="${wpX}" y1="${T}" x2="${wpX}" y2="${H - B}" stroke="#38bdf8" stroke-dasharray="3 2" stroke-width="1.2"/>
      <line x1="${kX}" y1="${T}" x2="${kX}" y2="${H - B}" stroke="#a78bfa" stroke-dasharray="3 2" stroke-width="1.2"/>
      ${bars}
      <text x="${wpX}" y="${H - 6}" fill="#38bdf8" font-size="9.5" text-anchor="middle" font-family="monospace">WP ${wpS.toFixed(5)}</text>
      <text x="${kX}" y="${H - 6}" fill="#a78bfa" font-size="9.5" text-anchor="middle" font-family="monospace">Kelvin ${kS.toFixed(5)}</text>
    </svg>`;
}

function renderAuditPanel(struct) {
  const el = document.getElementById('audit-details');
  const docEl = document.getElementById('audit-doc-link');
  docEl.textContent = struct.verification_doc ? `Audit Report: ${struct.verification_doc}` : 'Independent Opus audit pending';
  const chk = struct.geom_checks;
  const plat = struct.plateau_diagnostics;
  if (!chk) {
    el.innerHTML = '<div class="audit-item"><div class="audit-k">Status</div><div class="audit-v warn">No mesh audit JSON attached</div></div>';
    return;
  }
  const items = [
    ['Space-Filling & Equal Vol', chk.space_filling_volume_exact ? 'PASS' : 'FAIL', chk.space_filling_volume_exact],
    ['Max Cell Vol Rel Error', chk.max_cell_volume_rel_err.toExponential(2), chk.max_cell_volume_rel_err < 1e-11],
    ['Shared-Face 2-Occ Exact', (chk.shared_face_exact_2occ_opposite_orient ?? chk.shared_face_exact_2body_opposite_orient) ? 'PASS (2.000×)' : 'FAIL', Boolean(chk.shared_face_exact_2occ_opposite_orient ?? chk.shared_face_exact_2body_opposite_orient)],
    ['Watertight / Zero Open Edges', chk.all_watertight_zero_open_edges ? 'PASS (0 open)' : 'FAIL', chk.all_watertight_zero_open_edges],
    ['Zero Torus Holonomy', chk.all_holonomy_zero ? 'PASS (0 err)' : 'FAIL', chk.all_holonomy_zero],
    ['Euler Characteristic', chk.all_euler_chi_eq_2 ? 'PASS (χ = 2)' : 'FAIL', chk.all_euler_chi_eq_2],
    ['Plateau Dihedral Mean', plat?.triple_junction_dihedral_deg?.mean ? `${plat.triple_junction_dihedral_deg.mean.toFixed(3)}°` : '—', true],
    ['Tetrahedral Vertex Mean', plat?.tetrahedral_vertex_angle_deg?.mean ? `${plat.tetrahedral_vertex_angle_deg.mean.toFixed(3)}°` : '—', true],
  ];
  el.innerHTML = items.map(([k, v, ok]) => `
    <div class="audit-item">
      <div class="audit-k">${k}</div>
      <div class="audit-v ${ok ? 'ok' : 'warn'}">${v}</div>
    </div>`).join('');
}

// --- Application State & Controller ---
const state = {
  manifest: null,
  meshCache: new Map(),
  primaryId: null,
  compareId: null,
  compareMode: false,
  autoRotate: false,
  syncCam: true,
};

let vpPrimary, vpCompare;

async function fetchMesh(url) {
  if (!url) return null;
  if (state.meshCache.has(url)) return state.meshCache.get(url);
  const res = await fetch(url);
  const data = await res.json();
  state.meshCache.set(url, data);
  return data;
}

function formatFaceHist(hist) {
  if (!hist) return '';
  return Object.entries(hist).map(([g, n]) => `${n}×${g}-gon`).join(', ');
}

function renderCellList(meshData) {
  const list = document.getElementById('cell-list');
  const badge = document.getElementById('cell-count-badge');
  if (!meshData) { list.innerHTML = ''; badge.textContent = '0'; return; }
  badge.textContent = `${meshData.cells.length} cells`;
  list.innerHTML = '';
  meshData.cells.forEach((cell, idx) => {
    const colHex = '#' + colorForCell(cell, idx).toString(16).padStart(6, '0');
    const div = document.createElement('div');
    div.className = 'cell-item' + (vpPrimary.selectedCellId === cell.id ? ' selected' : '');
    div.innerHTML = `
      <span class="cell-swatch" style="background:${colHex}"></span>
      <div class="cell-info">
        <span>Cell #${cell.id} (F=${cell.foam_face_count})</span>
        <span>A=${(cell.surface_area / Math.pow(cell.volume, 2 / 3)).toFixed(4)}</span>
      </div>`;
    div.title = `${formatFaceHist(cell.foam_face_gon_hist)} | V=${cell.volume.toFixed(6)}`;
    div.addEventListener('click', () => selectCell(cell.id));
    list.appendChild(div);
  });
}

function selectCell(cellId) {
  vpPrimary.selectedCellId = vpPrimary.selectedCellId === cellId ? null : cellId;
  vpPrimary.applyVisualState();
  const readout = document.getElementById('vp-primary-cell-readout');
  if (vpPrimary.selectedCellId !== null && vpPrimary.currentData) {
    const c = vpPrimary.currentData.cells.find((x) => x.id === vpPrimary.selectedCellId);
    const sNorm = c.surface_area / Math.pow(c.volume, 2 / 3);
    readout.textContent = `Isolated Cell #${c.id} | F=${c.foam_face_count} (${formatFaceHist(c.foam_face_gon_hist)}) | V=${c.volume.toFixed(9)} | S_cell=${sNorm.toFixed(6)}`;
  } else {
    readout.textContent = 'Orbit: Left-drag · Zoom: Scroll · Pan: Right-drag · Click cell to isolate';
  }
  renderCellList(vpPrimary.currentData);
}

async function loadPrimary(sid) {
  const s = state.manifest.structures.find((x) => x.id === sid);
  if (!s) return;
  state.primaryId = sid;

  document.querySelectorAll('.struct-item').forEach((el) => {
    el.classList.toggle('active', el.dataset.id === sid);
  });
  document.getElementById('vp-primary-title').textContent = s.name;
  const badge = document.getElementById('vp-primary-badge');
  badge.textContent = s.opus_verified ? 'OPUS L3 VERIFIED' : 'AUDIT PENDING';
  badge.className = 'badge ' + (s.opus_verified ? 'verified' : 'pending');
  document.getElementById('vp-primary-metrics').textContent =
    `S_cell=${s.S_cell?.toFixed(9) ?? '—'} | A=${s.A_sphere?.toFixed(6) ?? '—'} | Q=${s.Q_iso?.toFixed(6) ?? '—'}`;

  const meshData = await fetchMesh(s.mesh_url);
  vpPrimary.loadMeshData(meshData);
  renderCellList(meshData);
  renderConvergenceChart(document.getElementById('convergence-chart'), s);
  renderLandscapeChart(document.getElementById('landscape-chart'), state.manifest, sid);
  renderAuditPanel(s);
  updateCompareDelta();
}

async function loadCompare(sid) {
  const s = state.manifest.structures.find((x) => x.id === sid);
  if (!s) return;
  state.compareId = sid;
  document.getElementById('vp-compare-title').textContent = s.name;
  const badge = document.getElementById('vp-compare-badge');
  badge.textContent = s.opus_verified ? 'OPUS L3 VERIFIED' : 'AUDIT PENDING';
  badge.className = 'badge ' + (s.opus_verified ? 'verified' : 'pending');
  document.getElementById('vp-compare-metrics').textContent =
    `S_cell=${s.S_cell?.toFixed(9) ?? '—'} | A=${s.A_sphere?.toFixed(6) ?? '—'}`;
  const meshData = await fetchMesh(s.mesh_url);
  vpCompare.loadMeshData(meshData);
  updateCompareDelta();
}

function updateCompareDelta() {
  const p = state.manifest?.structures.find((x) => x.id === state.primaryId);
  const c = state.manifest?.structures.find((x) => x.id === state.compareId);
  const el = document.getElementById('vp-compare-delta');
  if (!p || !c || p.S_cell == null || c.S_cell == null) return;
  const diff = p.S_cell - c.S_cell;
  const pct = (diff / c.S_cell) * 100;
  const sign = diff >= 0 ? '+' : '';
  el.textContent = `Primary (${p.name}) vs Reference (${c.name}): ΔS_cell = ${sign}${diff.toFixed(9)} (${sign}${pct.toFixed(4)}%)`;
}

function populateUI(manifest) {
  const kpi = manifest.kpi;
  document.getElementById('manifest-timestamp').textContent = `Updated ${manifest.generated_utc}`;
  document.getElementById('kpi-wp-area').textContent = kpi.wp_baseline_S_cell ? kpi.wp_baseline_S_cell.toFixed(9) : '—';
  document.getElementById('kpi-wp-sub').textContent =
    `Linear UB: ${kpi.wp_baseline_linear_ub?.toFixed(6) ?? '—'} · Kelvin: ${kpi.kelvin_baseline_S_cell?.toFixed(6) ?? '—'}`;

  if (kpi.best_candidate) {
    document.getElementById('kpi-best-cand').textContent = kpi.best_candidate.S_cell.toFixed(9);
    const d = kpi.best_candidate.delta_vs_wp;
    document.getElementById('kpi-best-cand-sub').textContent =
      `${kpi.best_candidate.name} (ΔWP: ${d >= 0 ? '+' : ''}${d.toFixed(6)})`;
  } else {
    document.getElementById('kpi-best-cand').textContent = 'Baseline Only';
    document.getElementById('kpi-best-cand-sub').textContent = 'Awaiting first Cycle 1 candidate discovery';
  }
  document.getElementById('kpi-explored').textContent = String(kpi.total_explored);
  document.getElementById('kpi-explored-sub').textContent = `Cataloged 3D meshes: ${kpi.total_cataloged}`;
  document.getElementById('kpi-verified').textContent = `${kpi.total_verified} / ${kpi.total_cataloged}`;
  document.getElementById('kpi-verified-sub').textContent = kpi.wp_verified
    ? 'Baselines independently audited by Opus L3'
    : 'V1 Opus L3 baseline audit in progress';

  const list = document.getElementById('structure-list');
  const sel = document.getElementById('compare-select');
  list.innerHTML = '';
  sel.innerHTML = '';

  manifest.structures.forEach((s) => {
    const div = document.createElement('div');
    div.className = 'struct-item';
    div.dataset.id = s.id;
    div.innerHTML = `
      <div class="struct-row">
        <span class="struct-name">${s.name}</span>
        <span class="struct-area">${s.S_cell ? s.S_cell.toFixed(6) : '—'}</span>
      </div>
      <div class="struct-meta">
        <span>${s.space_group} · N=${s.n_cells}</span>
        <span>${s.opus_verified ? '✓ Verified' : '⋯ Pending'}</span>
      </div>`;
    div.addEventListener('click', () => loadPrimary(s.id));
    list.appendChild(div);

    const opt = document.createElement('option');
    opt.value = s.id;
    opt.textContent = `${s.name} (${s.S_cell?.toFixed(6) ?? '—'})`;
    sel.appendChild(opt);
  });

  if (manifest.structures.length > 0) {
    loadPrimary(manifest.structures[0].id);
    const second = manifest.structures[1] || manifest.structures[0];
    sel.value = second.id;
    loadCompare(second.id);
  }
}

async function init() {
  vpPrimary = new FoamViewport(document.getElementById('canvas-primary'), (cid) => selectCell(cid));
  vpCompare = new FoamViewport(document.getElementById('canvas-compare'), null);

  let syncing = false;
  vpPrimary.controls.addEventListener('change', () => {
    if (!state.syncCam || !state.compareMode || syncing) return;
    syncing = true;
    vpCompare.camera.position.copy(vpPrimary.camera.position);
    vpCompare.controls.target.copy(vpPrimary.controls.target);
    vpCompare.controls.update();
    syncing = false;
  });

  document.getElementById('btn-compare-toggle').addEventListener('click', (e) => {
    state.compareMode = !state.compareMode;
    const wrap = document.getElementById('viewports-wrap');
    const cbox = document.getElementById('vp-compare-box');
    wrap.classList.toggle('compare', state.compareMode);
    wrap.classList.toggle('single', !state.compareMode);
    cbox.classList.toggle('hidden', !state.compareMode);
    e.target.textContent = `Side-by-Side Compare: ${state.compareMode ? 'ON' : 'OFF'}`;
    vpPrimary.resize();
    vpCompare.resize();
  });

  document.getElementById('compare-select').addEventListener('change', (e) => loadCompare(e.target.value));
  document.getElementById('explode-slider').addEventListener('input', (e) => {
    const val = parseFloat(e.target.value);
    document.getElementById('explode-val').textContent = val.toFixed(2);
    vpPrimary.explodeAmount = val;
    vpCompare.explodeAmount = val;
    vpPrimary.applyVisualState();
    vpCompare.applyVisualState();
  });
  document.getElementById('opacity-slider').addEventListener('input', (e) => {
    const val = parseFloat(e.target.value);
    document.getElementById('opacity-val').textContent = val.toFixed(2);
    vpPrimary.opacity = val;
    vpCompare.opacity = val;
    vpPrimary.applyVisualState();
    vpCompare.applyVisualState();
  });
  document.getElementById('chk-wireframe').addEventListener('change', (e) => {
    vpPrimary.wireframe = e.target.checked;
    vpCompare.wireframe = e.target.checked;
    vpPrimary.applyVisualState();
    vpCompare.applyVisualState();
  });
  document.getElementById('chk-bbox').addEventListener('change', (e) => {
    vpPrimary.bboxGroup.visible = e.target.checked;
    vpCompare.bboxGroup.visible = e.target.checked;
  });
  document.getElementById('chk-autorotate').addEventListener('change', (e) => {
    vpPrimary.controls.autoRotate = e.target.checked;
    vpCompare.controls.autoRotate = e.target.checked;
  });
  document.getElementById('chk-sync-cam').addEventListener('change', (e) => {
    state.syncCam = e.target.checked;
  });
  document.getElementById('btn-reset-cam').addEventListener('click', () => {
    vpPrimary.resetCamera();
    vpCompare.resetCamera();
  });
  document.getElementById('btn-show-all-cells').addEventListener('click', () => {
    vpPrimary.selectedCellId = null;
    vpPrimary.applyVisualState();
    renderCellList(vpPrimary.currentData);
    document.getElementById('vp-primary-cell-readout').textContent =
      'Orbit: Left-drag · Zoom: Scroll · Pan: Right-drag · Click cell to isolate';
  });
  document.getElementById('btn-export-stl').addEventListener('click', () => {
    if (!vpPrimary.currentData) return;
    const suffix = vpPrimary.selectedCellId !== null ? `_cell${vpPrimary.selectedCellId}` : '_unitcell';
    exportBinarySTL(vpPrimary.currentData, vpPrimary.selectedCellId, `${state.primaryId}${suffix}.stl`);
  });
  document.getElementById('btn-export-obj').addEventListener('click', () => {
    if (!vpPrimary.currentData) return;
    const suffix = vpPrimary.selectedCellId !== null ? `_cell${vpPrimary.selectedCellId}` : '_unitcell';
    exportOBJ(vpPrimary.currentData, vpPrimary.selectedCellId, `${state.primaryId}${suffix}.obj`);
  });

  window.addEventListener('resize', () => {
    vpPrimary.resize();
    vpCompare.resize();
  });

  const res = await fetch('data/manifest.json?t=' + Date.now());
  state.manifest = await res.json();
  populateUI(state.manifest);

  function animate() {
    requestAnimationFrame(animate);
    vpPrimary.render();
    if (state.compareMode) vpCompare.render();
  }
  animate();
}

init();

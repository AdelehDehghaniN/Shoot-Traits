# -*- coding: utf-8 -*-
"""
Leaf GUI Application
---------------------------
This GUI application allows users to:

1- Select input and output folders: Choose a folder containing leaf images and a destination folder for saving the results.
2- Process each leaf image individually:
    2-1- Generate a binary leaf mask, detect the leaf centerline, and automatically estimate the petiole-to-blade transition using two methods (Kneedle and hinge detection).
    2-2- Calculate and display the separated leaf blade and petiole regions based on the selected transition point.
    2-3- USer choose between Short and Long petiole length options based on visual inspection.
    2-3- User csn switch between Short and Long to compare the resulting segmentation. The displayed segmentation and measurements are updated automatically whenever the selection changes.
    2-4- User confirm the preferred segmentation before proceeding to the next image.
3- Save the results, including:
    3-1- Binary leaf masks.
    3-2- An Excel file containing the following leaf traits:
        * Filename     
        * TotalLeafArea_px
        * LeafBladeArea_px
        * PetioleArea_px
        * LeafAspectRatio
        * PetioleLength_px
        *TotalLeafArea_cm2
        *LeafBladeArea_cm2
        *PetioleArea_cm2
        *PetioleLength_cm
        *Resolution                  


Author: Adeleh

"""

import os
import glob
import tkinter as tk
from tkinter import filedialog, messagebox
import numpy as np
import pandas as pd
import scipy as sp
import cv2
import skimage
from collections import deque
from skimage.io import imread, imsave
from skimage.filters import gaussian, threshold_multiotsu
from skimage.morphology import remove_small_objects
from scipy.ndimage import binary_fill_holes,label, distance_transform_edt, binary_dilation
from skimage.morphology import disk
import skimage.draw
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

###############################################################################
########## FUNCTIONS ##########
###############################################################################
def find_centerline(mask: np.ndarray, smooth: bool = True,
                    smoothing: float = None,
                    section_len: int = 50,
                    max_angle_deg: float = 30.0):
    """
    Full pipeline: mask → oriented, pruned, branch-free centerline.
 
    Parameters
    ----------
    mask          : boolean 2-D array
    smooth        : whether to fit a smoothing spline to the raw pixel path
    smoothing     : spline smoothing factor (passed to smooth_path)
    section_len   : section length in pixels for the angle-pruning step
    max_angle_deg : maximum allowed angle between any section and the first
                    section before the centerline is truncated (default 30°)
 
    Returns
    -------
    centerline : (N, 2) array of (row, col), oriented petiole → blade
    skeleton   : boolean array, same shape as mask
    """
    skel = skimage.morphology.skeletonize(mask)
    pixel_list, adj, endpoints = skeleton_to_graph(skel)
 
    path_indices = longest_endpoint_path(adj, endpoints)
    raw_coords   = np.array([pixel_list[i] for i in path_indices])
 
    # Post-process: orient + angle-prune
    pruned_coords = postprocess_centerline(raw_coords, mask,
                                           section_len=section_len,
                                           max_angle_deg=max_angle_deg)
 
    if smooth and len(pruned_coords) >= 4:
        centerline_coords = smooth_path(pruned_coords, smoothing=smoothing)
    else:
        centerline_coords = pruned_coords
 
    return centerline_coords, skel


def skeleton_to_graph(skel: np.ndarray):
    """
    Convert skeleton pixel array to:
      - pixel_list : list of (row, col) for each skeleton pixel
      - adj        : dict  pixel_index → list of neighbor pixel_indices
      - endpoints  : list of pixel_indices where n_neighbors == 1
    """
    _OFFSETS = [(-1,-1),(-1,0),(-1,1),
              (0,-1),        ( 0,1),
              ( 1,-1),( 1,0),( 1,1)]
    
    rows, cols  = np.where(skel)
    pixel_list  = list(zip(rows.tolist(), cols.tolist()))
    pixel_index = {px: i for i, px in enumerate(pixel_list)}
    
    adj       = {i: [] for i in range(len(pixel_list))}
    endpoints = []
    
    for i, (r, c) in enumerate(pixel_list):
        neighbors = []
        for dr, dc in _OFFSETS:
            nb = (r + dr, c + dc)
            if nb in pixel_index:
                neighbors.append(pixel_index[nb])
        adj[i] = neighbors
        if len(neighbors) == 1:
            endpoints.append(i)
    
    return pixel_list, adj, endpoints


def longest_endpoint_path(adj: dict, endpoints: list):
    """
    Double-BFS trick to find the diameter of the skeleton tree:
      1. BFS from an arbitrary endpoint → find the farthest endpoint A.
      2. BFS from A → find the farthest endpoint B and reconstruct path A→B.
    
    This gives the longest branch-free path through the skeleton, which
    corresponds to the leaf's main axis regardless of curvature.
    """
    if len(endpoints) < 2:
        raise ValueError(
            "Skeleton has fewer than 2 endpoints – the mask may be too small "
            "or already circular."
        )
    
    # Pass 1: arbitrary start → farthest endpoint A
    dist0, _  = bfs(endpoints[0], adj)
    ep_A      = max((ep for ep in endpoints if ep in dist0),
                    key=lambda ep: dist0[ep])
    
    # Pass 2: from A → farthest endpoint B, reconstruct path
    distA, prevA = bfs(ep_A, adj)
    ep_B         = max((ep for ep in endpoints if ep in distA),
                       key=lambda ep: distA[ep])
    
    return reconstruct_path(ep_B, prevA)


def bfs(source: int, adj: dict):
    """
    BFS from source.  Returns:
      dist : dict  node → distance (in hops)
      prev : dict  node → predecessor (for path reconstruction)
    """
    dist  = {source: 0}
    prev  = {source: None}
    queue = deque([source])
    
    while queue:
        u = queue.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                prev[v] = u
                queue.append(v)
    
    return dist, prev


def reconstruct_path(target: int, prev: dict):
    path = []
    node = target
    while node is not None:
        path.append(node)
        node = prev[node]
    return path[::-1]


def postprocess_centerline(coords: np.ndarray, mask: np.ndarray,
                            section_len: int = 50,
                            max_angle_deg: float = 30.0):
    """
    Orient the centerline so it runs petiole → blade tip, then truncate it
    at the first section that deviates sharply from the leaf's main direction.
 
    Step 1 — Orient petiole → blade
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The distance transform of the mask gives the local half-width at every
    point along the centerline.  The petiole is the narrow end (small DT
    values) and the blade tip is the wide-then-tapering far end.  We compare
    the mean DT over the first 10 % of the path with the mean over the last
    10 %, and flip the array if needed so index 0 is always the petiole end.
 
    Step 2 — Section-wise angle pruning
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Starting from the petiole end, divide the centerline into non-overlapping
    sections of `section_len` pixels.  The direction of each section is the
    vector from its first to its last point.
 
    Compare each section's direction to the *first* section's direction
    (which is the most reliable — it lies in the petiole / proximal blade
    where the leaf axis is clearest).  The moment a section's angle relative
    to the first section exceeds `max_angle_deg`, the centerline is truncated
    at the start of that offending section.
 
    Using the first section as the fixed reference (rather than comparing
    consecutive sections) prevents cumulative drift from gradually accepting
    an increasingly bent path.
 
    Parameters
    ----------
    coords        : (N, 2) array of (row, col) — the raw centerline from BFS
    mask          : boolean 2-D mask (used for the distance transform)
    section_len   : number of centerline pixels per section (default 50)
    max_angle_deg : maximum allowed angle between any section and the first
                    section (default 30°)
 
    Returns
    -------
    pruned : (M, 2) array of (row, col), M ≤ N, oriented petiole → blade
    """
    if len(coords) < 2:
        return coords
 
    # ------------------------------------------------------------------
    # Step 1: assign petiole (start) and blade (end) via distance transform
    # ------------------------------------------------------------------
    dt = sp.ndimage.distance_transform_edt(mask)
 
    # Sample the first and last 10 % of the path (at least 3 points each)
    n       = len(coords)
    sample  = max(3, n // 10)
    rows0, cols0 = coords[:sample, 0].astype(int), coords[:sample, 1].astype(int)
    rows1, cols1 = coords[-sample:, 0].astype(int), coords[-sample:, 1].astype(int)
 
    mean_dt_start = dt[rows0, cols0].mean()
    mean_dt_end   = dt[rows1, cols1].mean()
 
    # Flip so that index 0 = petiole (narrower end)
    if mean_dt_start > mean_dt_end:
        coords = coords[::-1].copy()
 
    # ------------------------------------------------------------------
    # Step 2: section-wise angle pruning from the petiole end
    # ------------------------------------------------------------------
    n = len(coords)
 
    # Build section boundary indices: 0, section_len, 2*section_len, …, n
    boundaries = list(range(0, n, section_len))
    if boundaries[-1] != n - 1:
        boundaries.append(n - 1)
 
    # Need at least 2 sections to compare
    if len(boundaries) < 3:
        return coords
 
    truncate_at = n   # default: keep everything
 
    for k in range(2, len(boundaries) - 1):
        prev_start = boundaries[k - 1]
        prev_end   = boundaries[k]
        sec_start  = boundaries[k]
        sec_end    = boundaries[k + 1]
 
        # Compare each section to the immediately preceding section,
        # not to section 1.  This allows gradual curves (e.g. a bent
        # petiole) to be followed naturally, while still catching any
        # sudden change in direction between two adjacent sections.
        prev_dir = coords[prev_end]  - coords[prev_start]
        sec_dir  = coords[sec_end]   - coords[sec_start]
        angle    = _angle_between_deg(prev_dir, sec_dir)
 
        if angle > max_angle_deg:
            truncate_at = sec_start
            break
 
    return coords[:truncate_at]


def _angle_between_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    """Unsigned angle in degrees between two 2-D vectors.
    Returns 0 if either vector is zero-length."""
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 == 0 or n2 == 0:
        return 0.0
    return np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)))


def smooth_path(coords: np.ndarray, n_points: int = 500, smoothing: float = None):
    """
    Fit a parametric B-spline through the path coordinates and resample it.
    
    Parameters
    ----------
    coords    : (N, 2) array of (row, col)
    n_points  : number of points in the resampled output
    smoothing : spline smoothing factor (None = auto, 0 = interpolating spline)
    
    Returns
    -------
    smooth_coords : (n_points, 2) array of (row, col)
    """
    if smoothing is None:
        smoothing = len(coords) * 2.0      # gentle smoothing by default
    
    x = coords[:, 1].astype(float)        # col → x
    y = coords[:, 0].astype(float)        # row → y
    
    k = min(3, len(coords) - 1)           # cubic spline if enough points
    tck, _   = sp.interpolate.splprep([x, y], s=smoothing, k=k)
    x_s, y_s = sp.interpolate.splev(np.linspace(0, 1, n_points), tck)
    
    return np.column_stack([y_s, x_s])    # back to (row, col)


def find_onset_kneedle(distances: np.ndarray) -> int:
    """
    Find the petiole-to-blade onset as the "convex knee" of the distance
    profile — the point that lies furthest below the diagonal when the
    rising portion of the curve is normalised to [0, 1] × [0, 1].
 
    This is equivalent to finding where the curve transitions from
    slow/flat growth to rapid growth, expressed purely geometrically.
    No window or threshold parameter is required.
 
    Parameters
    ----------
    distances : 1-D array of smoothed distance-transform values along the
                centerline, ordered petiole → blade tip.
 
    Returns
    -------
    onset_idx : int
    """
    peak = int(np.argmax(distances))
 
    x_norm = np.arange(peak) / (peak - 1)
    y_norm = (distances[:peak] - distances[0]) / (distances[peak - 1] - distances[0])
 
    # For a convex curve (rises steeply then levels off) the knee is where
    # the normalised curve dips furthest *below* the diagonal y = x,
    # i.e. the minimum of (y_norm - x_norm).
    return int(np.argmin(y_norm - x_norm))

def find_centerline_coordinates(centerline_coords, transition_idx, distancesCenterline, image):
    cx, cy = centerline_coords[transition_idx]
    x1, y1 = centerline_coords[transition_idx - 5]
    x2, y2 = centerline_coords[transition_idx + 5]
    
    dx = x2 - x1
    dy = y2 - y1
    
    px = -dy
    py = dx
    
    length = np.sqrt(px**2 + py**2)
    px /= length
    py /= length
    
    L = distancesCenterline[transition_idx] * 20
    
    x_start = bounds(int(cx - px * L/2), 0, image.shape[0] - 2)
    y_start = bounds(int(cy - py * L/2), 0, image.shape[1] - 2)
    x_end   = bounds(int(cx + px * L/2), 0, image.shape[0] - 2)
    y_end   = bounds(int(cy + py * L/2), 0, image.shape[1] - 2)
    
    return x_start, y_start, x_end, y_end


def bounds(x, xmin, xmax):
    """
    define bounds of image window
    """
    if (x <= xmin): #if x is smaller than xmin, set x to xmin
        x = xmin
    elif ( x >= xmax):   #if x is larger than xmax, set x to xmax
        x = xmax
    return(x)


def find_stable_window(distances: np.ndarray,
                       window_range: range = range(15, 55, 5),
                       tolerance_px: int = 8) -> tuple[int, int]:
    """
    Identify the optimal smooth_window for find_onset_derivative by finding
    the plateau of stability: the range of window values over which the
    detected onset changes by less than `tolerance_px`.
 
    The centre of the longest stable plateau is returned as the best window.
    The kneedle result is also returned as a parameter-free cross-check.
 
    Parameters
    ----------
    distances    : 1-D distance array.
    window_range : window sizes to test.  Default range(15, 55, 5).
    tolerance_px : max allowed spread (max - min onset) within a stable group.
 
    Returns
    -------
    best_window : int   — recommended smooth_window value
    knee_idx    : int   — kneedle onset (for cross-validation)
    """
    results  = [(w, find_onset_derivative(distances, smooth_window=w))
                for w in window_range]
    windows  = [r[0] for r in results]
    onsets   = [r[1] for r in results]
 
    # Find the longest run of windows where the onset is within tolerance_px
    best_start, best_len = 0, 1
    cur_start,  cur_len  = 0, 1
 
    for i in range(1, len(onsets)):
        group_onsets = onsets[cur_start:i + 1]
        if max(group_onsets) - min(group_onsets) <= tolerance_px:
            cur_len += 1
            if cur_len > best_len:
                best_len   = cur_len
                best_start = cur_start
        else:
            cur_start = i
            cur_len   = 1
 
    stable_windows = windows[best_start: best_start + best_len]
    best_window    = stable_windows[len(stable_windows) // 2]   # centre of plateau
    knee_idx       = find_onset_kneedle(distances)
 
    return best_window, knee_idx

def find_onset_derivative(distances: np.ndarray,
                          smooth_window: int = 30,
                          n_std: float = 3.0,
                          min_run: int = 10) -> int:
    """
    Find the onset as the first position where the smoothed first derivative
    *sustainably* rises above the petiole baseline.
 
    Steps
    -----
    1. Compute and smooth the first derivative with a uniform filter of width
       `smooth_window`.
    2. Auto-detect the petiole baseline region as everything up to the trough
       in the smoothed derivative (where growth temporarily slows before the
       main rise).
    3. Compute baseline = median(d1_smooth[:petiole_end]) and
       threshold = baseline + n_std * std(d1_smooth[:petiole_end]).
    4. Walk forward from the baseline region and return the start of the first
       run of at least `min_run` consecutive points that all exceed the
       threshold.
 
    The `min_run` requirement prevents single-point spikes from triggering a
    false early detection.
 
    Parameters
    ----------
    distances     : 1-D array of smoothed distance values (petiole → blade).
    smooth_window : width of the uniform smoothing filter applied to the
                    derivative.  Larger = less sensitive to local noise but
                    may shift the detected point slightly later.
                    Recommended range: 20–40.  Default 30.
    n_std         : threshold = baseline + n_std * std.  Higher = later / more
                    conservative detection.  Default 3.0.
    min_run       : number of consecutive above-threshold points required
                    before declaring an onset.  Default 10.
 
    Returns
    -------
    onset_idx : int
    """
    peak   = int(np.argmax(distances))
    d1     = np.gradient(distances)
    d1_sm  = sp.ndimage.uniform_filter1d(d1, size=smooth_window)
 
    # Auto-detect end of petiole plateau: the trough of the smoothed derivative
    # in the first half of the rising portion (where growth temporarily slows).
    half        = peak // 2
    petiole_end = int(np.argmin(d1_sm[:half])) + 5   # +5 px safety margin
 
    baseline  = np.median(d1_sm[:petiole_end])
    std_base  = np.std(d1_sm[:petiole_end])
    threshold = baseline + n_std * std_base
 
    onset = None
    run   = 0
    for i in range(petiole_end, peak):
        if d1_sm[i] > threshold:
            run += 1
            if run >= min_run and onset is None:
                onset = i - min_run + 1
        else:
            run = 0
 
    return onset if onset is not None else petiole_end

def find_transition_hinge(Distance, search_start=1, search_frac=0.6, ramp_len=300):
    """
    Detect the petiole-to-blade transition using a piecewise linear hinge model.
    
    Model:
        Before hinge: constant width
        After hinge:  linearly increasing width
    Notes
    -----
    For each candidate hinge position, a least-squares model is fitted:

        Distance(x) = a + b * max(0, x - i)

    where:
        a : estimated baseline width.
        b : slope after the hinge position.
        i : candidate hinge position.

    Only models with a positive post-hinge slope (b > 0) are considered.
    If no candidate satisfies this condition, the function returns
    search_star

    The optimal hinge is the position that minimizes the total sum of squared errors (SSE).
    Fit: constant width up to i, then a linear ramp. Best i = petiole/blade transition.
    
    
    Parameters
    ----------
    Distance : array-like 1D array containing the distance values (leaf width profile)
                 along the centerline, from the petiole towards the blade.

    search_start : int, default=1
                   First index to consider as a potential hinge position.

    search_frac : float, default=0.6
                 Fraction of the total profile length that defines the upper limit
                 for the hinge-position search. Only indices before
                 int(len(Distance) * search_frac) are evaluated.

     ramp_len : int, default=300
                Maximum number of data points, starting from the beginning of
                the profile, included in each piecewise linear fit. The fitting
                interval ends at min(len(Distance), i + ramp_len), where i is
                the candidate hinge position.

     Returns
     -------
     int
         Index of the optimal hinge position, corresponding to the
         estimated petiole-to-blade transition.

     
    """
    n = len(Distance)
    best_i, best_sse = search_start, np.inf
    for i in range(search_start, int(n * search_frac)):
         j_end = min(n, i + ramp_len)
         x = np.arange(j_end)
         A = np.column_stack([np.ones(j_end), np.clip(x - i, 0, None)])
         coef, *_ = np.linalg.lstsq(A, Distance[:j_end], rcond=None)
         sse = np.sum((A @ coef - Distance[:j_end]) ** 2)
         if coef[1] > 0 and sse < best_sse:      # width must increase after the hinge
             best_i, best_sse = i, sse
    return best_i


def split_blade_petiole(leaf, cut_pts, centerline_coords, strip=1):
    """
   Separate a binary leaf mask into leaf blade and petiole regions
   using a cut line and centerline endpoint information.

   The cut line is drawn across the leaf and dilated to ensure that
   it separates the petiole from the blade. Any remaining pixels,
   including pixels in the cut strip or disconnected fragments, are
   assigned to the nearest region (petiole or blade) using a
   distance transform.

   Parameters
   ----------
   leaf : 2D numpy.ndarray of bool
       Binary leaf mask, where True represents leaf pixels and
       False represents background pixels.

   cut_pts : tuple or list of 4 numeric values
       Coordinates defining the cut line as (x0, y0, x1, y1).
       The line is drawn between these two points and then dilated
       to create a strip separating the petiole and blade.

   centerline_coords : array-like of shape (N, 2)
       Coordinates of the leaf centerline, ordered from the petiole
       end to the blade end. The first coordinate is used to identify
       the petiole region, and the last coordinate identifies the
       blade region. Coordinates are interpreted as (row, column).

   strip : int, default=1
       Radius of the disk used to dilate the cut line, controlling
       its thickness. Larger values produce a wider separating strip.

   Returns
   -------
   blade : 2D numpy.ndarray of bool
       Binary mask containing the leaf blade pixels.

   petiole : 2D numpy.ndarray of bool
       Binary mask containing the petiole pixels.

   Raises
   ------
   ValueError
       If the cut does not separate the leaf into at least two
       connected regions, or if the petiole and blade endpoints
       are assigned to the same connected region.

   Notes
   -----
   1. The cut line is removed from the leaf mask, and connected
      components are identified using 8-connectivity.

   2. The regions containing the first and last centerline
      coordinates are identified as the petiole and blade,
      respectively.

   3. Remaining pixels are assigned to the nearest identified
      region using a Euclidean distance transform.
   """
    x0, y0, x1, y1 = [int(round(v)) for v in cut_pts]
    cut = np.zeros(leaf.shape, bool)
    rr, cc = skimage.draw.line(x0, y0, x1, y1)
    ok = (rr >= 0) & (rr < leaf.shape[0]) & (cc >= 0) & (cc < leaf.shape[1])
    cut[rr[ok], cc[ok]] = True
    cut = binary_dilation(cut, disk(strip))          # uniform thickness at any angle

    lab, n = label(leaf & ~cut, structure=np.ones((3, 3)))
    if n < 2:
        raise ValueError("The cut did not separate blade and petiole.")

    def label_at(pt):
        r, c = int(round(pt[0])), int(round(pt[1]))
        if lab[r, c] > 0:
            return lab[r, c]
        _, idx = distance_transform_edt(lab == 0, return_indices=True)
        return lab[idx[0][r, c], idx[1][r, c]]

    pet_lbl = label_at(centerline_coords[0])         # assumes index 0 = petiole end
    blade_lbl = label_at(centerline_coords[-1])
    if pet_lbl == blade_lbl:
        raise ValueError("Petiole and blade ended up in the same region.")

    seed = np.zeros(leaf.shape, np.uint8)
    seed[lab == pet_lbl] = 1
    seed[lab == blade_lbl] = 2
    _, idx = distance_transform_edt(seed == 0, return_indices=True)
    nearest = seed[idx[0], idx[1]]                   # every pixel (strip, fragments) gets assigned

    petiole = leaf & (nearest == 1)
    blade = leaf & (nearest == 2)
    return blade, petiole

class LeafGUI(tk.Tk):

    DEFAULT_BTN_BG = "#f0f0f0"
    ACTIVE_BTN_BG = "#4a90d9"
    ACTIVE_BTN_FG = "white"
    GREEN_BTN_BG = "#B7E4C7"
    GREEN_BTN_FG = "#24543A"
    SKIP_BTN_BG = "#B7D7F0"
    SKIP_BTN_FG = "#24496B" 

    def __init__(self):
        super().__init__()
        self.title("Leaf_GUI")
        self.geometry("1000x600")
        self.minsize(700, 550)

        self.input_dir = ""
        self.output_dir = ""
        self.output_file_path = ""
        self.image_files = []
        self.current_index = -1
        self.results = []

        self._build_ui()

    # ---------------------------------------------------------
    # UI construction — kept in the same style as the supplied GUI
    def _build_ui(self):
        control = tk.Frame(self)
        control.pack(side=tk.TOP, fill=tk.X, padx=6, pady=6)

        self.input_btn = tk.Button(control, text="Select Image Folder",command=self.select_input_folder )
        self.input_btn.pack(side=tk.LEFT, padx=3)

        self.output_btn = tk.Button(control, text="Select Output Folder",command=self.select_output_folder)
        self.output_btn.pack(side=tk.LEFT, padx=3)

        self.start_btn = tk.Button(control, text="Start",bg=self.GREEN_BTN_BG,fg=self.GREEN_BTN_FG, state=tk.DISABLED,command=self.start_processing)
        self.start_btn.pack(side=tk.LEFT, padx=3)
        
        info = tk.Frame(self)
        info.pack(side=tk.TOP, fill=tk.X, padx=6)

        self.folders_var = tk.StringVar(value="No Folder Selected")
        tk.Label(info, textvariable=self.folders_var, fg="gray30",anchor="w", justify="left" ).pack(side=tk.TOP, fill=tk.X)

        self.status_var = tk.StringVar(
            value="Please Select Input and Output Folders and then click 'Start'"  )
        tk.Label(self, textvariable=self.status_var,font=("Arial", 12, "bold")).pack(side=tk.TOP, pady=(4, 0))

        self.progress_var = tk.StringVar(value="")
        tk.Label(self, textvariable=self.progress_var).pack(side=tk.TOP, pady=(0, 4))
        
        # short or long Petiole lenght selection
        self.lenght_var = tk.StringVar(value="short")
        lenght_frame = tk.LabelFrame(control,text="Petiole Length",padx=5, pady=2)
        lenght_frame.pack(side=tk.LEFT, padx=5)
        tk.Radiobutton(lenght_frame,text="Short",variable=self.lenght_var,value="short",
                       command=self.update_petiole_display).pack(side=tk.LEFT)
        tk.Radiobutton(lenght_frame, text="Long", variable=self.lenght_var, value="long",
                       command=self.update_petiole_display).pack(side=tk.LEFT)
        
        # Optional resolution entry
        tk.Label(control, text="Resolution (cm/pixel):").pack(side=tk.LEFT, padx=(10, 2))              
        self.resolution_entry = tk.Entry(control, width=8, fg="gray")
        self.resolution_entry.pack(side=tk.LEFT, padx=3)
        self.resolution_entry.insert(0, "Optional")
        def clear_resolution_placeholder(event):
            if self.resolution_entry.get() == "Optional":
                self.resolution_entry.delete(0, tk.END)
                self.resolution_entry.config(fg="black")
        def restore_resolution_placeholder(event):
            if not self.resolution_entry.get().strip():
                self.resolution_entry.insert(0, "Optional")
                self.resolution_entry.config(fg="gray")
        self.resolution_entry.bind("<FocusIn>", clear_resolution_placeholder)
        self.resolution_entry.bind("<FocusOut>", restore_resolution_placeholder)
        
        self.confirm_btn = tk.Button(control,text="Confirm",bg=self.GREEN_BTN_BG,fg=self.GREEN_BTN_FG,state=tk.DISABLED,command=self.confirm_current_image)
        self.confirm_btn.pack(side=tk.LEFT, padx=12)
        
        self.skip_btn = tk.Button(control, text="Skip",bg=self.SKIP_BTN_BG,fg=self.SKIP_BTN_FG,state=tk.DISABLED, command=self.skip_current_image)
        self.skip_btn.pack(side=tk.LEFT, padx=3)

        self.all_buttons = [self.input_btn, self.output_btn, self.start_btn, self.skip_btn]

        ### Plot
        self.fig = Figure(figsize=(14, 5))
        # Left panel: original image
        self.ax_original = self.fig.add_subplot(131)
        self.ax_original.axis("off")
        # Right panel: binary mask
        self.ax_mask = self.fig.add_subplot(132)
        self.ax_mask.axis("off")
        # Right panel: petiole detection
        self.ax_petiole = self.fig.add_subplot(133)
        self.ax_petiole.axis("off")
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(side=tk.TOP,fill=tk.BOTH,expand=True,padx=6,pady=(0, 6))

    # ---------------------------------------------------------
    def highlight_button(self, button):
        for b in self.all_buttons:
            if b == self.start_btn:
                b.config(bg=self.GREEN_BTN_BG, fg=self.GREEN_BTN_FG)
            elif b == self.skip_btn:
                b.config(bg=self.SKIP_BTN_BG, fg=self.SKIP_BTN_FG)
            else:
                b.config(bg=self.DEFAULT_BTN_BG, fg="black")

    # ---------------------------------------------------------
    # Input/output folder selection — same pattern as supplied GUI
    def select_input_folder(self):
        folder = filedialog.askdirectory(
            title="Select a Folder Containing JPG Images" )
        if not folder:
            return

        self.highlight_button(self.input_btn)

        if not os.path.isdir(folder):
            messagebox.showerror("Invalid Folder", "Please Select a Folder")
            return

        self.input_dir = folder

        # Match the supplied GUI's input reading: JPG files in the
        # selected folder (not recursive; lowercase .jpg pattern).
        extensions = ['*.jpg', '*.jpeg', '*.png', '*.tif']
        self.image_files = [f for ext in extensions for f in glob.glob(os.path.join(folder, ext))]

        self.update_folder_label()

        if not self.image_files:
            messagebox.showerror(
                "No Images Found",
                "Please Select a Folder Containing Leaf Images" )
            self.start_btn.config(state=tk.DISABLED)
            return

        self.check_ready()

    def select_output_folder(self):
        folder = filedialog.askdirectory(title="Select Output Folder")
        if not folder:
            return

        self.highlight_button(self.output_btn)

        if not os.path.isdir(folder):
            messagebox.showerror("Invalid Folder", "Please Select a Folder")
            return

        self.output_dir = folder
        self.output_file_path = os.path.join(folder, "Leaf_Traits.xlsx")
        self.update_folder_label()
        self.check_ready()

    def update_folder_label(self):
        input_status = "✓ Set" if self.input_dir else "✗ Not set"
        output_status = "✓ Set" if self.output_dir else "✗ Not set"
        self.folders_var.set(
            f"Input folder: {input_status}  |  Images found: {len(self.image_files)}\n"
            f"Output folder: {output_status}"  )

    def check_ready(self):
        if self.image_files and self.output_dir:
            self.start_btn.config(state=tk.NORMAL)
   
    # ---------------------------------------------------------
    # Processing loop — automatic, using the user's segmentation steps
    def start_processing(self):
        self.highlight_button(self.start_btn)

        self.start_btn.config(state=tk.DISABLED)
        self.input_btn.config(state=tk.DISABLED)
        self.output_btn.config(state=tk.DISABLED)
        self.confirm_btn.config(state=tk.DISABLED)

        self.results = []
        self.current_index = 0

        self.mask_dir = os.path.join(self.output_dir, "BinaryMasks")
        os.makedirs(self.mask_dir, exist_ok=True)

        self.show_current_image()

    def show_current_image(self):

        # Check whether all images have been reviewed
        if self.current_index >= len(self.image_files):
            self._save_results()
            return

        image_path = self.image_files[self.current_index]
        filename = os.path.basename(image_path)
        base_name = os.path.splitext(filename)[0]

        self.progress_var.set( f"Image {self.current_index + 1}/{len(self.image_files)}")

        # Disable both Confirm and Skip until the current image is ready
        self.confirm_btn.config(state=tk.DISABLED)
        self.skip_btn.config(state=tk.DISABLED)

        # Reset pending results
        self.pending_mask = None
        self.pending_result = None
        self.pending_mask_path = None

        try:
            # Read original image
            image = imread(image_path)

        # Use the green channel for RGB images
            if image.ndim == 3:
                if image.shape[2] < 3:
                    raise ValueError( f"Unsupported image shape: {image.shape}" )

                image_green = image[:, :, 1]

            elif image.ndim == 2:
                image_green = image

            else:
                raise ValueError(f"Unsupported image shape: {image.shape}")

            # Gaussian smoothing
            image_gaussian = gaussian(image_green,sigma=2.0,preserve_range=True)

            # Multi-Otsu thresholding
            thresholds = threshold_multiotsu(image_gaussian, classes=3 )
            otsu_image = image_gaussian > thresholds[0]

            # Clean the binary mask
            bw = binary_fill_holes(otsu_image)
            sbw = remove_small_objects( bw.astype(bool), max_size=1699 )

            # Calculate area
            area_pixels = int(np.sum(sbw))
            ###Contour
            mask_uint8 = sbw.astype(np.uint8)
            contours, _ = cv2.findContours(mask_uint8, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
            # Assume the largest contour corresponds to the rosette
            Contour = max(contours, key=cv2.contourArea)
            
            ###minAreaRect
            rect = cv2.minAreaRect(Contour)
            (center_x, center_y), (width1, height1), angle = rect
            width = min(width1,height1)
            height = max(width1,height1)
            leaf_aspect = (width/height)

            # Store the result temporarily until Confirm is clicked
            self.pending_mask = sbw.astype(bool)

            self.pending_mask_path = os.path.join(self.mask_dir, base_name + ".png" )
            
            # ---------------------------------------------------------
            # Petiole detection using PetioleExtractionUpdated.py

            # Keep only the largest connected leaf object
            image_labeled, _ = sp.ndimage.label(self.pending_mask)
            regions = skimage.measure.regionprops(image_labeled)

            if not regions:
                raise ValueError("No leaf object found in the binary mask.")

            largest_region = max(regions, key=lambda region: region.area)

            image_leaf = image_labeled == largest_region.label
            image_leaf_filled = sp.ndimage.binary_fill_holes(image_leaf)


            # Find the centerline
            centerline_coords, skeleton = find_centerline( image_leaf_filled, max_angle_deg=25, section_len=50)

            if len(centerline_coords) < 42:
                raise ValueError("Centerline is too short for petiole detection." )


            # Calculate the distance transform
            image_dt = sp.ndimage.distance_transform_edt(image_leaf_filled)

            distances_centerline = np.array([ image_dt[int(round(x)), int(round(y))]
                                             for x, y in centerline_coords])

            # Smooth the distance profile
            distances_smoothed = sp.signal.savgol_filter( distances_centerline,41, 3)

            # Find the transition using the two methods

            # Method 1: Kneedle
            t_kneedle = find_onset_kneedle(distances_smoothed)

      
            # Method 2 : fit (hinge regression) on the width profile is more stable than a slope ratio, which blows up when slope_before is near 0.
            t_hinge = find_transition_hinge(distances_smoothed)

            self.petiole_options = { "short": int(np.clip( round((t_kneedle + t_hinge) / 2),6, len(centerline_coords) - 6 )),
                                    "long": int(np.clip(t_kneedle, 6, len(centerline_coords) - 6 ))}
           
            # Store the data needed for updating the display
            self.current_image = image
            self.current_base_name = base_name
            self.image_leaf_filled = image_leaf_filled
            self.centerline_coords = centerline_coords
            self.distances_centerline = distances_centerline
            self.area_pixels = area_pixels
            self.leaf_aspect = leaf_aspect

            # Display the initially selected option
            self.update_petiole_display()

            self.status_var.set( "Click Confirm." )

            self.confirm_btn.config(state=tk.NORMAL)
            self.skip_btn.config(state=tk.NORMAL)

            # Wait for the user
            self.confirm_btn.config(state=tk.NORMAL)
            self.skip_btn.config(state=tk.NORMAL)

        except Exception as exc:

            # Show the original image if it could be read
            self.ax_original.clear()
            self.ax_mask.clear()
            self.ax_petiole.clear()

            try:
                self.ax_original.imshow(image, cmap="gray")
                self.ax_original.set_title(f"Original: {filename}")

            except Exception:
                self.ax_original.set_title( f"Could not read: {filename}" )

            self.ax_original.axis("off")
            self.ax_mask.axis("off")
            self.ax_petiole.axis("off")

            # Show the error on the right
            self.ax_mask.clear()
            self.ax_mask.text(0.5, 0.5, f"Segmentation failed:\n{exc}",ha="center",va="center", wrap=True )
            self.ax_mask.axis("off")
            
          

            self.status_var.set(f"Could not process {filename}. "
                                "Click Skip to skip this image." )

            # Do not allow confirmation of a failed image
            self.confirm_btn.config(state=tk.DISABLED)

            # Skip the failed image
            self.skip_btn.config(state=tk.NORMAL)

        self.canvas.draw_idle()
    
    def update_petiole_display(self):

        # Do nothing if an image is not ready
        if not hasattr(self, "petiole_options") or self.petiole_options is None:
            return

        option = self.lenght_var.get()
        final_idx = self.petiole_options[option]

        centerline_coords = self.centerline_coords
        image_leaf_filled = self.image_leaf_filled

        # Calculate perpendicular cut line
        x_start, y_start, x_end, y_end = (find_centerline_coordinates(centerline_coords,final_idx,
                                         self.distances_centerline,image_leaf_filled))

        # Separate blade and petiole
        blade_mask, petiole_mask = split_blade_petiole( image_leaf_filled, (x_start, y_start, x_end, y_end),centerline_coords)

        blade_area = int(blade_mask.sum())
        petiole_area = self.area_pixels - blade_area

        # Calculate petiole length
        seg = centerline_coords[:final_idx + 1]

        petiole_length = float(np.hypot(*np.diff(seg, axis=0).T).sum())

        image_petiole_labeled = ( blade_mask.astype(np.uint8)+ 2 * petiole_mask.astype(np.uint8))

        # Update pending result
        self.pending_result = {"Filename": self.current_base_name,
                               "PetioleLengthOption": option,
                               "TotalLeafArea_px": self.area_pixels,
                               "LeafBladeArea_px": blade_area,
                               "PetioleArea_px": petiole_area,
                               "LeafAspectRatio": self.leaf_aspect,
                               "PetioleLength_px": petiole_length }

        # Display original image
        self.ax_original.clear()
        self.ax_original.imshow(self.current_image)
        self.ax_original.axis("off")

        # Display binary mask
        self.ax_mask.clear()
        self.ax_mask.imshow(self.pending_mask, cmap="gray",vmin=0,vmax=1 )
        self.ax_mask.axis("off")

        # Display petiole segmentation
        self.ax_petiole.clear()
        self.ax_petiole.imshow( image_petiole_labeled, cmap="nipy_spectral",interpolation="nearest" )

        # Centerline
        self.ax_petiole.plot(centerline_coords[:, 1], centerline_coords[:, 0],color="white",linewidth=0.8,alpha=0.7)

        # Cut line
        self.ax_petiole.plot( [y_start, y_end], [x_start, x_end], color="#AA4499",linewidth=2)

        self.ax_petiole.axis("off")

        self.fig.tight_layout()
        self.canvas.draw_idle()

       
    def confirm_current_image(self):
        
        self.petiole_options = None
        # Do nothing if there is no result waiting for confirmation
        if self.pending_result is None:
            return

        try:
            # Save the binary mask only after confirmation
            if self.pending_mask is not None:
                imsave(self.pending_mask_path,self.pending_mask.astype(np.uint8) * 255,check_contrast=False )

            # Copy the confirmed measurements
            result_to_save = self.pending_result.copy()

            # Read optional resolution
            resolution_text = self.resolution_entry.get().strip()

            if resolution_text.lower() not in ("optional", ""):
                try:
                    resolution = float(resolution_text)

                    if resolution <= 0:
                        raise ValueError

                except ValueError:
                    messagebox.showerror("Invalid Resolution","Please enter a positive number or leave the field empty."        )
                    return

                # Convert pixel measurements to cm-based measurements
                result_to_save.update({"TotalLeafArea_cm2": (result_to_save["TotalLeafArea_px"] * resolution**2),
                                    "LeafBladeArea_cm2": (result_to_save["LeafBladeArea_px"] * resolution**2),
                                   "PetioleArea_cm2": (result_to_save["PetioleArea_px"] * resolution**2),
                                   "PetioleLength_cm": (result_to_save["PetioleLength_px"] * resolution),
                                   "Resolution": resolution })

                # Add the result
            self.results.append(result_to_save)

        except Exception as exc:  
            messagebox.showerror("Could Not Save Mask",f"Could not save the binary mask:\n{exc}" )
            return

        # Move to the next image only after confirmation
        self.current_index += 1

        self.pending_mask = None
        self.pending_result = None
        self.pending_mask_path = None

        # Disable Confirm while preparing the next image
        self.confirm_btn.config(state=tk.DISABLED)
        self.skip_btn.config(state=tk.DISABLED)

        # Display the next image
        self.after(10, self.show_current_image)
    
    def skip_current_image(self):

        # Record the skipped image name for the status message
        filename = os.path.basename(self.image_files[self.current_index])

        # Do not save the mask or measurements
        self.pending_mask = None
        self.pending_result = None
        self.pending_mask_path = None

        # Disable both buttons
        self.confirm_btn.config(state=tk.DISABLED)
        self.skip_btn.config(state=tk.DISABLED)

        # Update status
        self.status_var.set(f"Skipped: {filename}")

        # Move to the next image
        self.current_index += 1

        self.after(10, self.show_current_image)

    def _save_results(self):
        try:
            df = pd.DataFrame(self.results)
            df.to_excel(self.output_file_path, index=False)

            failed = sum( 1 for row in self.results
                         if pd.isna(row.get("Blade Area [px]", np.nan)))

            successful = len(self.results) - failed

            self.status_var.set(f"Processing complete: {successful} successful")
            self.status_var.set("Processing complete.")
            self.progress_var.set("")

            self.ax_original.clear()
            self.ax_mask.clear()
            self.ax_petiole.clear()

            self.ax_original.axis("off")
            self.ax_mask.axis("off")
            self.ax_petiole.axis("off")

            self.canvas.draw_idle()

            self.start_btn.config(state=tk.NORMAL)
            self.input_btn.config(state=tk.NORMAL)
            self.output_btn.config(state=tk.NORMAL)
            self.confirm_btn.config(state=tk.DISABLED)
            self.skip_btn.config(state=tk.DISABLED)
            messagebox.showinfo("Done",  "All images have been processed.")
       
        except Exception as exc:
            self.start_btn.config(state=tk.NORMAL)
            messagebox.showerror("Could Not Save Excel File", str(exc))


if __name__ == "__main__":
    gui = LeafGUI()
    gui.mainloop()

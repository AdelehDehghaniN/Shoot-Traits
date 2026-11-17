# -*- coding: utf-8 -*-
"""
Rosette GUI Application
---------------------------------
This GUI application allows users to:
1- Select input and output folders: Choose a folder containing cleaned rosette images and a destination folder for saving the results.
2- Process each rosette image individually:
    User selection: Click on the rosette center to define its position.
    User adjustment: Define the radius of the removal circle as a percentage of the image size.
    Automatic detection: Detect the leaf tips and display them directly on the image canvas.
    User correction: Add missing leaf tips using the left mouse button and remove incorrectly detected leaf tips using the right mouse button.
    User confirmation: Confirm the selected center, removal circle, and leaf tips before proceeding to the next image.
3- Save the results, including:
    3-1- Rosette binary masks.
    3-2- Annotated PNG images showing the rosette center, removal circle, and leaf tips.
    3-3- A running Excel file containing the following rosette traits:
        * Filename
        * RosetteCenter_(x,y) — both coordinates stored as a tuple in one column, e.g. (250, 180).
        * ProjectedRosetteArea_px
        * RosettePerimeter_px
        * Circularity
        * Compactness
        * Skewness
        * InnerExclusionPercentage_%
        * NumberInitialLeaves
        * NumberDeletedLeaves
        * NumberFinalLeaves
        * ProjectedRosetteArea_cm2
        * RosettePerimeter_cm
        *Resolution

Author: Adeleh
"""

import os
import glob
import cv2
import numpy as np
import pandas as pd
import scipy as sp
import skimage
from skimage import color
from skimage.feature import peak_local_max
# from skimage.io import imsave
from skimage.filters import gaussian
from skimage.morphology import remove_small_objects,remove_small_holes,opening,closing,disk
from sklearn.cluster import DBSCAN
import tkinter as tk
from tkinter import filedialog, messagebox
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

###############################################################################
########## FUNCTIONS ##########
###############################################################################
def load_centers(centersPath):
    if centersPath is None:
        return {}
    df = pd.read_csv(centersPath)
    centers = {}
    for _, row in df.iterrows():
        cx, cy = map(float, row['Center'].strip('()').split(','))
        # print("(" + str(cy) + "," + str(cx) + ")")
        centers[row['Filename']] = (cx, cy)
    return centers


def get_center(centers, filepath):
    return centers.get(filepath.name, None)


def find_enclosing_circle(image, manual=False, center=None):
    '''
    Find the minimum enclosing circle of an object in a grayscale image.
    ----------
    image : 2D uint8 array
    
    Returns
    -------
    binary: 2D uint8 array (0/255), or None if no object is found
    (cx, cy): int, center of object mass
    radius: int, radius of minimum enclosing circle
    '''
    if np.max(image) == 255:
        _, binary = cv2.threshold(image, 127, 255, cv2.THRESH_BINARY)
    else:
        _, binary = cv2.threshold(image, 0.5, 1, cv2.THRESH_BINARY)
    contours, _ = cv2.findContours(binary, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    if len(contours) == 0:
        return(None, None, None)
    all_points = np.vstack(contours)
    if manual:
        pts = all_points.reshape(-1, 2).astype(np.float32)
        cx, cy = center
        distances = np.sqrt((pts[:, 0] - cy)**2 + (pts[:, 1] - cx)**2)
        radius = float(np.max(distances))
    else: 
        (cy, cx), radius = cv2.minEnclosingCircle(all_points)
    return binary, (int(round(cx)), int(round(cy))), int(np.ceil(radius))


def pad_image(image, center, radius, padding=5):
    """
    Pad a binary image so that a minimum enclosing circle fits fully
    within the image borders.
    ----------
    image: 2D array
    center: tuple (cx, cy) — circle center in image coordinates
    radius: circle radius in pixels
    padding: extra pixels beyond the circle edge (default 5)
    
    Returns
    ----------
    imagePadded: 2D padded numpy aray
    newCenter: tuple of new circle center
    """
    cx, cy = center
    h, w   = image.shape
    pad_top    = max(0, int(np.ceil(padding + radius - cx)))
    pad_bottom = max(0, int(np.ceil(padding + radius - (h - cx))))
    pad_left   = max(0, int(np.ceil(padding + radius - cy)))
    pad_right  = max(0, int(np.ceil(padding + radius - (w - cy))))
    imagePadded = np.pad(image, ((pad_top, pad_bottom), (pad_left, pad_right)), mode="constant", constant_values=0)
    newCenter = (cx + pad_top, cy + pad_left)
    return imagePadded, newCenter


def generate_ring_radii(maxRings, maxSize):
    '''
    Generate the rings from the provided size of the minimum enclosing circle.
    ----------
    maxRings: int number of rings to create
    maxSize: int radius of minimum enclosing circle
    
    Returns
    ----------
    radii: list of ring radii
    '''
    for n in range(2, maxRings + 1):
        width = maxSize / n
        radii = [int((i + 1) * width) for i in range(n)]
    return(radii)


def calculate_ring_areas(binary, center, radii):
    """
    Object and total pixel counts per ring.
    ----------
    binary: 2D uint8 array
    center: tuple (cx, cy) — circle center in image coordinates
    radii: circle radii in pixels

    Returns
    -------
    object_areas: list of object area in each ring
    ring_areas: list of ring areas
    """
    cx, cy = center
    prevMask = np.zeros_like(binary) * 1
    objectAreas, ringAreas = [], []
    for idx, r in enumerate(radii):
        circleMask = np.zeros_like(binary) * 1
        cv2.circle(circleMask, (cy, cx), int(r-1), 255, thickness=-1)
        ringMask = cv2.subtract(circleMask, prevMask)
        prevMask = circleMask.copy()
        objectInMask = cv2.bitwise_and(binary, binary, mask=ringMask)
        objectAreas.append(float(np.count_nonzero(objectInMask)))
        ringAreas.append(float(np.count_nonzero(ringMask)))
    return np.asarray(objectAreas), np.asarray(ringAreas)

############################################################################################
class RosetteGUI(tk.Tk): 
     
    # ---- button highlight colors ----
    DEFAULT_BTN_BG = "#f0f0f0"
    GREEN_BTN_BG = "#B7E4C7"
    GREEN_BTN_FG = "#24543A"
    SKIP_BTN_BG = "#B7D7F0"
    SKIP_BTN_FG = "#24496B"         # Dark blue text            

    def __init__(self):
        super().__init__()
        self.title("Rosette_GUI")
        self.geometry("1100x600")
        self.minsize(700, 550)

        # ---- workflow state ----
        self.input_dir = ""
        self.output_dir = ""
        self.output_file_path = ""
        self.image_files = []
        self.current_index = -1

        self.mode = None                 # "select_center" or "edit_leaves"
        self.raw_image = None            # Real image
        self.current_mask = None         # binary green mask (uint8)
        self.center = None
        self.radius = 0
        self.plant_radius = 0            #stores the original rosette radius
        self.circle_percent = tk.DoubleVar(value=30.0)
        self.removed_circle_o = None     # Image with the center circle removed
        self.gray_display = None         # RGB version used for display
        self.current_points = []         # list of (y, x) leaf-tip coordinates
        
        self.circle_applied = False
        self.initial_points = []
        self.initial_num_leaves = 0
        self.deleted_points = 0
        self.added_points = 0

        self.results = []

        self._build_ui()
#-------------------------------------------------------------------------------------------------------------
    # UI construction
    def _build_ui(self):
        control = tk.Frame(self)
        control.pack(side=tk.TOP, fill=tk.X, padx=6, pady=6)

        self.input_btn = tk.Button(control, text="Select Image Folder",command=self.select_input_folder)
        self.input_btn.pack(side=tk.LEFT, padx=3)
 
        self.output_btn = tk.Button(control, text="Select Output Folder",command=self.select_output_folder)
        self.output_btn.pack(side=tk.LEFT, padx=3)
        
        self.start_btn = tk.Button(control, text="Start", bg=self.GREEN_BTN_BG, fg=self.GREEN_BTN_FG, state=tk.DISABLED,command=self.start_processing)
        self.start_btn.pack(side=tk.LEFT, padx=3)
        
             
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

           
        tk.Label(control, text="Center exclusion (%):").pack(side=tk.LEFT, padx=(15, 2))
        self.circle_percent_entry = tk.Entry(control, textvariable=self.circle_percent, width=6)
        self.circle_percent_entry.pack(side=tk.LEFT, padx=3)
        self.circle_percent_entry.bind("<KeyRelease>", self.update_circle_preview)
        self.confirm_btn = tk.Button(control, text="Apply",bg=self.GREEN_BTN_BG, fg=self.GREEN_BTN_FG,state=tk.DISABLED,command=self.handle_confirm)

       
        
        self.confirm_btn.pack(side=tk.LEFT, padx=3)

        self.skip_btn = tk.Button(control, text="Skip", bg=self.SKIP_BTN_BG, fg=self.SKIP_BTN_FG, state=tk.DISABLED,command=self.next_image)
        self.skip_btn.pack(side=tk.LEFT, padx=3)
        
        # keep a list of all the buttons so we can reset/highlight them
        self.all_buttons = [self.input_btn, self.output_btn, self.start_btn,
                             self.confirm_btn, self.skip_btn]
 

        info = tk.Frame(self)
        info.pack(side=tk.TOP, fill=tk.X, padx=6)

        self.folders_var = tk.StringVar(value="No Folder Selected")
        tk.Label(info, textvariable=self.folders_var, fg="gray30",anchor="w", justify="left").pack(side=tk.TOP, fill=tk.X)

        self.status_var = tk.StringVar(value="Please Select Input and Output Folders and then click 'Start'")
        tk.Label(self, textvariable=self.status_var, font=("Arial", 12, "bold")) \
            .pack(side=tk.TOP, pady=(4, 0))

        self.progress_var = tk.StringVar(value="")
        tk.Label(self, textvariable=self.progress_var).pack(side=tk.TOP, pady=(0, 4))


        self.fig = Figure(figsize=(5, 5))
        self.ax = self.fig.add_subplot(111)
        self.ax.axis("off")
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True,padx=6, pady=(0, 6))
        self.canvas.mpl_connect("button_press_event", self.on_click)


#-------------------------------------------------------------------------------------------------------        
### Input and output folder selection

    def select_input_folder(self):
        folder = filedialog.askdirectory(title="Select a Folder Containing Rosette Images")
        if not folder:
            return
        
        if not os.path.isdir(folder):
           messagebox.showerror("Invalid Folder", "Please Select a Folder")
           return

        self.input_dir = folder
        extensions = ['*.jpg', '*.jpeg', '*.png', '*.tif']
        self.image_files = [f for ext in extensions for f in glob.glob(os.path.join(folder, ext))]
        self.update_folder_label()
        if not self.image_files:
            messagebox.showerror("No Images Found","Please Select a Folder Containing Images")
            self.start_btn.config(state=tk.DISABLED)
            return
        self.check_ready()

    def select_output_folder(self):
        folder = filedialog.askdirectory(title="Select Output Folder")
        if not folder:
            return
        
        if not os.path.isdir(folder):
            messagebox.showerror("Invalid Folder","Please Select a Folder")
            return
        self.output_dir = folder
        self.output_file_path = os.path.join(folder, "Rosette_Traits.xlsx")
        self.update_folder_label()
        self.check_ready()

    def update_folder_label(self):
        input_status = "✓ Set" if self.input_dir else "✗ Not set"
        output_status = "✓ Set" if self.output_dir else "✗ Not set"

        self.folders_var.set(f"Input folder: {input_status}  |  " f"Images found: {len(self.image_files)}\n"
        f"Output folder: {output_status}" )

    def check_ready(self):
        if self.image_files and self.output_dir:
            self.start_btn.config(state=tk.NORMAL)

#-------------------------------------------------------------------------------------------------------
### Main processing loop

    def start_processing(self):
        self.current_index = -1
        self.results = []
        self.skip_btn.config(state=tk.NORMAL)
        self.next_image()

    def next_image(self):
        self.current_index += 1

        if self.current_index >= len(self.image_files):
            messagebox.showinfo("Done", "All Images Are Processed")
            self.status_var.set("Processing Complete")
            self.progress_var.set("")
            self.confirm_btn.config(state=tk.DISABLED)
            self.skip_btn.config(state=tk.DISABLED)
            self.ax.clear()
            self.ax.axis("off")
            self.canvas.draw()
            return

        image_path = self.image_files[self.current_index]
        self.progress_var.set( f"Image {self.current_index + 1}/{len(self.image_files)} " )
        # Unlock resolution for the next image
        self.resolution_entry.config(state="normal")
        self.circle_percent_entry.config(state="normal")
        image = cv2.imread(image_path)
        if image is None:
            self.status_var.set(f"Could not read {os.path.basename(image_path)}, skipping.")
            self.next_image()
            return

        self.raw_image = image
        image_rgb = cv2.cvtColor(image, cv2.COLOR_BGR2RGB)

        mask = self.compute_green_mask(image_rgb)
        self.current_mask = mask
        
        contours, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        if not contours:
            self.status_var.set(f"No plant detected in {os.path.basename(image_path)}, skipping.")
            self.next_image()
            return

        largest_contour = max(contours, key=cv2.contourArea)
        (cx1, cy1), min_radius = cv2.minEnclosingCircle(largest_contour)
        self.plant_radius = min_radius
        self.radius = (float(self.circle_percent.get()) / 100.0) * self.plant_radius

        self.circle_applied = False
        self.circle_percent_entry.config(state="normal")
        self.mode = "select_center"
        self.center = None
        self.current_points = []
        self.initial_points = []
        self.initial_num_leaves = 0
        self.deleted_points = 0
        self.added_points = 0

        self.ax.clear()
        self.ax.imshow(image_rgb)
        self.ax.axis("off")
        self.canvas.draw()

        self.status_var.set("Click Rosette Center (left-click)")
        self.confirm_btn.config(state=tk.DISABLED)

    @staticmethod
    def compute_green_mask(image_rgb):
        image_hsv = color.rgb2hsv(image_rgb)
        hue, sat, val = image_hsv[:, :, 0], image_hsv[:, :, 1], image_hsv[:, :, 2]

        hue_mask = (hue > 0.18) & (hue < 0.45)
        sat_mask = sat > 0.2
        pale_mask = (sat > 0.1) & (val > 0.65)
        green_mask = (hue_mask & sat_mask) | pale_mask

        gaussian_mask = gaussian(green_mask.astype(float), 1.0) > 0.5

        plant_mask = remove_small_objects(gaussian_mask, 500)
        plant_mask = remove_small_holes(plant_mask, area_threshold=700)
        plant_mask = opening(plant_mask, disk(2))
        plant_mask = closing(plant_mask, disk(3))
        plant_mask = gaussian(plant_mask.astype(float), 0.8) > 0.5

        return plant_mask.astype(np.uint8) * 255

#----------------------------------------------------------------------------------------------------------
### Click handling 

    def on_click(self, event):
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return

        if self.mode == "select_center":
            self.center = (int(event.xdata), int(event.ydata))
            self.ax.clear()
            self.ax.imshow(cv2.cvtColor(self.raw_image, cv2.COLOR_BGR2RGB))
            self.ax.axis("off")
            self.update_circle_preview()
            self.confirm_btn.config(state=tk.NORMAL,text="Apply")
            self.status_var.set("Adjust the exclusion percentage."
                                "Click 'Apply Circle' if the circle looks right." )

        elif self.mode == "edit_leaves":
            y, x = int(event.ydata), int(event.xdata)
            if event.button == 1:  # left click = add
                self.current_points.append((y, x))
                self.added_points += 1
            elif event.button == 3:  # right click = remove nearby point
                old_count = len(self.current_points)
                self.current_points = [
                    pt for pt in self.current_points
                    if np.linalg.norm(np.array(pt) - np.array((y, x))) > 15
                ]
                new_count = len(self.current_points)

               # Count how many points were actually removed
                self.deleted_points += old_count - new_count
            self.redraw_leaf_points()

    def process_leaf_detection(self):
        cx, cy = self.center
        mask = self.current_mask

        circle_mask = np.zeros_like(mask)
        cv2.circle(circle_mask, (cx, cy), int(self.radius), 255, thickness=-1)
        inverted_mask = cv2.bitwise_not(circle_mask)
        removed_circle = cv2.bitwise_and(mask, inverted_mask)

        circle_mask_3ch = cv2.merge([circle_mask] * 3)
        inverted_mask_o = cv2.bitwise_not(circle_mask_3ch)
        removed_circle_o = cv2.bitwise_and(self.raw_image, inverted_mask_o)
        self.removed_circle_o = removed_circle_o
        self.gray_display = cv2.cvtColor(removed_circle_o, cv2.COLOR_BGR2RGB)

        dist = cv2.distanceTransform(removed_circle, cv2.DIST_L2, 5)
        coordinates = peak_local_max(dist, min_distance=40, threshold_abs=20)

        if len(coordinates) == 0:
            self.current_points = []
        else:
            db = DBSCAN(eps=95, min_samples=1).fit(coordinates)
            labels = db.labels_
            unique_coords = [coordinates[labels == label][0] for label in np.unique(labels)]
            self.current_points = [tuple(pt) for pt in unique_coords]
        # Save the automatically detected points before user editing
        self.initial_points = self.current_points.copy()
        self.initial_num_leaves = len(self.initial_points)

        self.mode = "edit_leaves"
        self.redraw_leaf_points()
        self.status_var.set("Left-click: Add leaf \n Right-click: Remove leaf \n  Click 'Confirm' To Continue"   )
        self.confirm_btn.config(state=tk.NORMAL, text="Confirm")
        
    def update_circle_preview(self, event=None):
        """Update the circle preview when the percentage changes."""
        if self.mode != "select_center" or self.center is None or self.circle_applied:
            return

        try:
            percentage = float(self.circle_percent_entry.get().strip())
        except ValueError:
            self.status_var.set("Enter a valid percentage between 0 and 100.")
            return

        if not 0 <= percentage <= 100:
            self.status_var.set("Percentage must be between 0 and 100.")
            return

        self.radius = (percentage / 100.0) * self.plant_radius

        self.ax.clear()
        self.ax.imshow(cv2.cvtColor(self.raw_image, cv2.COLOR_BGR2RGB))
        self.ax.plot(self.center[0], self.center[1], marker="o", color="#AA4499", markersize=7)

        circle = plt.Circle(self.center,self.radius, fill=False, edgecolor="cyan",linewidth=2 )
        self.ax.add_patch(circle)

        self.ax.set_title(f"Center exclusion: {percentage:g}%")
        self.ax.axis("off")
        self.canvas.draw_idle()

        self.status_var.set( "Check the circle, change the percentage if needed, "
                            "or click Apply Circle." )


    def handle_confirm(self):
        """Apply the circle or confirm the leaf count, depending on the mode."""
        if self.mode == "select_center":
            if self.center is None:
                messagebox.showwarning("Select Center","Please click the rosette center first." )
                return
            try:
                percentage = float(self.circle_percent_entry.get().strip())
            except ValueError:
                    messagebox.showerror("Invalid Percentage","Enter a number between 0 and 100.")
                    return

            if not 0 <= percentage <= 100:
                messagebox.showerror( "Invalid Percentage","Enter a number between 0 and 100." )
                return

            self.radius = (percentage / 100.0) * self.plant_radius
            # Lock the percentage entry
            self.circle_percent_entry.config(state="disabled")
            self.circle_applied = True

            # Show confirmation message
            self.status_var.set( f"Circle applied ({percentage:g}%). "
                                "The exclusion percentage can no longer be changed for this image.")
            # Lock resolution and circle percentage for this image
            self.resolution_entry.config(state="disabled")
            self.circle_percent_entry.config(state="disabled")
            self.process_leaf_detection()

        elif self.mode == "edit_leaves":
            self.confirm_and_next()

    def redraw_leaf_points(self):
        self.ax.clear()
        self.ax.imshow(self.gray_display)
        for y, x in self.current_points:
            self.ax.plot(x, y, 'r.', markersize=10)
        self.ax.set_title(f"Number of Leaves: {len(self.current_points)}")
        self.ax.axis("off")
        self.canvas.draw()
    
    # ---------------------------------------------------------
    ### Rosette Features Extraction

    def Rosette_features(self, image_path, num_leaves, resolution=None):
        
        ###Rosette Binary Mask
        # Convert to HSV
        image = cv2.imread(image_path)

        if image is None:
            raise ValueError(f"Could not read image: {image_path}")

        image_rgb = cv2.cvtColor(image, cv2.COLOR_BGR2RGB)
        imageHSV = color.rgb2hsv(image_rgb)
        hue = imageHSV[:, :, 0]
        sat = imageHSV[:, :, 1]
        val = imageHSV[:, :, 2]

        # Hue threshold (green)
        hueMask = (hue > 0.18) & (hue < 0.45)

        # Saturation  and value threshold
        satMask = sat > 0.2
        paleMask = (sat > 0.1) & (val > 0.65)

        # Combine
        GreenMask = (hueMask & satMask) | paleMask

        # Smooth
        GaussianMask = gaussian(GreenMask.astype(float), 1.0)> 0.5
        
        # Clean
        plantMask = remove_small_objects(GaussianMask, 500)
        plantMask = remove_small_holes(plantMask, area_threshold=700)
        plantMask = opening(plantMask, disk(2))
        plantMask = closing(plantMask, disk(3))
        plantMask= gaussian(plantMask.astype(float), 0.8) > 0.5
        mask_to_save = plantMask.astype(np.uint8) * 255

        # Create folder for binary masks
        mask_dir = os.path.join(self.output_dir, "BinaryMasks")
        os.makedirs(mask_dir, exist_ok=True)

        # Create mask filename
        base_name = os.path.splitext(os.path.basename(image_path))[0]
        parts = base_name.split("_")
        new_name = f"{parts[0]}_{parts[-1]}" if len(parts) > 1 else base_name

        mask_path = os.path.join(mask_dir, f"{new_name}.jpg")

        # Save binary mask as JPG, as in standalone workflow
        plt.imsave( mask_path, mask_to_save, cmap="gray", vmin=0, vmax=255)

        # Read saved JPG mask again
        saved_mask = cv2.imread(mask_path)


        if saved_mask is None:
            raise ValueError(f"Could not read saved mask: {mask_path}")

        # Convert saved mask to grayscale and threshold
        gray_image = cv2.cvtColor(saved_mask, cv2.COLOR_BGR2GRAY)

        _, binary = cv2.threshold(gray_image, 100, 255, cv2.THRESH_BINARY)         
        ### Feature Extraction
               
        ### Area
        area = np.sum(binary>0)
   
        
        ### Find contours
        # Make sure it is uint8
        binary_gray = binary.astype(np.uint8)
        contours, _ = cv2.findContours(binary_gray, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        # Assume the largest contour corresponds to the rosette
        largest_contour = max(contours, key=cv2.contourArea)
        contour_area = cv2.contourArea(largest_contour)
        perimeter = cv2.arcLength(largest_contour, True) 
      
        
        ###Area and PErimeter in Cm
        if resolution is not None:
            area_cm = area * (resolution ** 2)
            perimeter_cm = perimeter * resolution

        ### Circularity  
        # which is 1 for a perfect circle and goes down as far as 0 for highly non-circular shapes!
        circularity = (4 * np.pi * contour_area) / (perimeter ** 2) 


        ### Compactness
        # Ratio of the area to convex hull area
        hull = cv2.convexHull(largest_contour)
        hull_area = cv2.contourArea(hull)
        compactness = area/hull_area


        traits = { "ProjectedRosetteArea_px": area,
                 "RosettePerimeter_px": perimeter,
                 "Cicularity": circularity,
                 "Compactness": compactness}

        # If resolution is provided
        if resolution is not None:
            traits.update({ "ProjectedRosetteArea_cm2": area_cm,
                            "RosettePerimeter_cm": perimeter_cm,
                            "Resolution": resolution})

        return traits, mask_path

#---------------------------------------------------------------------------------------------------------
### Saving results 
    def Rosette_skewness(self, mask_path):
        # Read and preprocess the image, following the standalone workflow
        image_raw = skimage.io.imread(mask_path)

        if len(image_raw.shape) > 2 and image_raw.shape[2] > 2:
            image_raw = skimage.color.rgb2gray(image_raw)

        if image_raw.dtype != 'uint8':
            image_raw = skimage.util.img_as_ubyte(skimage.exposure.rescale_intensity(image_raw))

        # Use the center selected by the user in the GUI
        cx, cy = self.center
 

        # Find the enclosing circle using the selected center (in the SkewnessExtraction script it change the cx and cy )
        imageBinary, (cx, cy), radius = find_enclosing_circle(image_raw, manual=True, center=(cx, cy) )

        if imageBinary is None:
            return 0

        # Pad the image
        imageBinary = imageBinary * 1   
        image_padded, (cx_padded, cy_padded) = pad_image(imageBinary, (cx, cy), radius)

        # Always use 8 rings
        radii = generate_ring_radii(8, radius)

        # Calculate density ratios
        objectAreas, ringAreas = calculate_ring_areas(image_padded, (cx_padded, cy_padded), radii)

        densityRatios = np.array(objectAreas) / np.array(ringAreas)
        
        if np.std(densityRatios) == 0:
            skewnessNormalized = 0
        else:
            skewnessNormalized = sp.stats.skew(densityRatios)

        return skewnessNormalized
    
    def confirm_and_next(self):
        image_path = self.image_files[self.current_index]
        num_leaves = len(self.current_points)
        cx, cy = self.center

        resolution_text = self.resolution_entry.get().strip()
        # Treat the placeholder as an empty field
        if resolution_text.lower() in ("optional", ""):
            resolution = None
        else:          
           try:
               resolution = float(resolution_text)
               if resolution <= 0:
                   raise ValueError
           except ValueError:
                    messagebox.showerror("Invalid Resolution","Please enter a positive number or leave the field empty."        )
                    return

            
        Rosette_traits,mask_path = self.Rosette_features(image_path, num_leaves,resolution)
        skewness_normalized = self.Rosette_skewness(mask_path)
        
        
        base_name = os.path.splitext(os.path.basename(image_path))[0]
        parts = base_name.split('_')
        name = f"{parts[0]}_{parts[-1]}" if len(parts) > 1 else base_name

       
        # Store all results for this image
        self.results.append({
            "Filename": name,
            "RosetteCenter_(x,y)": (cx, cy),
            **Rosette_traits,
            "Skewness": skewness_normalized,
            "InnerExclusionPercentage_%": self.circle_percent.get(),
            "NumberInitialLeaves": self.initial_num_leaves,
            "NumberDeletedLeaves": self.deleted_points,
            "Added Leaves": self.added_points,
            "NumberFinalLeaves": num_leaves
            })
        

        # Save results to Excel
        df = pd.DataFrame(self.results)
        df.to_excel(self.output_file_path, index=False)

        
        # Create annotated image folder
        annotated_dir = os.path.join(self.output_dir, "AnnotatedImages")
        os.makedirs(annotated_dir, exist_ok=True)

        # Save annotated image showing leaf tips
        fig = Figure()
        ax = fig.add_subplot(111)

        ax.imshow(self.gray_display, cmap="gray")

        for y, x in self.current_points:
            ax.plot(x, y, 'r.', markersize=5)

        ax.set_title(f"Number of Leaves: {num_leaves}")
        ax.axis("off")

        annotated_path = os.path.join(annotated_dir, f"{name}.png")
        fig.savefig(annotated_path, bbox_inches="tight", dpi=300)
  

        self.next_image()


if __name__ == "__main__":
    gui = RosetteGUI()
    gui.mainloop()

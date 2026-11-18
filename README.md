# Shoot-Traits
# Automated Plant Phenotyping GUIs 🌱

A collection of Python-based graphical user interfaces (GUIs) for automated plant phenotyping. These tools facilitate the extraction of rosette- and leaf-level morphological traits from plant images using image processing and segmentation techniques.

The repository contains two independent applications:

- **Rosette GUI:** Automated extraction of rosette-level morphological traits.
- **Leaf GUI:** Automated extraction of leaf-level morphological traits.

## 1. Contents

```text
Shoot-Phenotyping/
│
├── Code/
│   ├── Leaf_GUI.py
│   ├── Rosette_GUI.py
│
├── Demo/
│   ├── Bur-0_rosette_17.jpg
│   └── Bur-0_rosette_27.jpg
│   └── Bay-0_leaf_17.jpg
│   └── Bur-0_leaf_27.jpg
│
├── requirements.txt
│
└── README.md
```

## 2. Requirements

The applications are developed in Python and use the following libraries:

- NumPy
- Pandas
- Matplotlib
- Pillow
- SciPy
- scikit-image
- OpenPyXL

Tkinter creates the graphical user interfaces and is included in most standard Python installations.

See `requirements.txt` for the complete list of dependencies.

## 3. Installation

**Step 1. Clone the repository**

```bash
git clone https://github.com/AdelehDehghaniN/Shoot-Traits.git
```

**Step 2. Navigate to the project directory**

```bash
cd Shoot-Traits
```

**Step 3. Create a virtual environment (recommended)**

```bash
python -m venv venv
```

Activate the environment:

Windows:
```bash
venv\Scripts\activate
```

Linux / macOS:
```bash
source venv/bin/activate
```

**Step 4. Install the required packages**

```bash
python -m pip install -r requirements.txt
```

**Step 5. Run the applications**

Navigate to the corresponding GUI folder and execute its main Python script:

```bash
python Rosette_GUI.py
```

or

```bash
python Leaf_GUI.py
```

*Replace the script names above with the actual entry-point filenames if they differ.*


## 4. Rosette Traits

The Rosette GUI is designed for automated phenotyping of plant rosette images.

Users can select image folders, view the generated binary masks, inspect detected leaves, manually correct them, and extract rosette morphological features.

### Workflow

#### 1. Image Loading

Select the folder containing the rosette images, then choose an output folder to save the generated results. Click "Start" to begin the workflow.
<p align="center">
  <img src="Doc-Images/1.png" width="55%">
</p>

#### 2. Rosette Center and Inner Exclusion Circle

The GUI displays the rosette image. Click on the center of the rosette to define its position, then enter a percentage value to adjust the radius of the inner exclusion circle.
The selected center and exclusion circle will be displayed on the image for visual inspection.
Optionally, enter the image resolution (pixels per cm) to obtain trait measurements in both pixels and centimeters. If the resolution field is left empty, measurements will be reported in pixels only.
Click "Apply" once the settings are satisfactory.
<p align="center">
  <img src="Doc-Images/2.png" width="55%">
</p>

#### 3. Leaf Detection and Manual Correction

Detected leaves will be displayed on the rosette image for visual inspection and manual correction.
- Add leaves: Left-click on a missing leaf.
- Delete leaves: Right-click on an incorrectly detected leaf.
Once the corrections are complete, click "Confirm" to proceed.
<p align="center">
  <img src="Doc-Images/3.png" width="55%">
  <img src="Doc-Images/4.png" width="55%">
</p>

#### 4. Rosette Trait Calculation

The GUI automatically calculates the rosette morphological traits based on the final segmentation and corrected leaf detection results.

#### 5. Export Results

The following outputs are automatically exported to the selected output folder:
- **Binary masks:** Saved separately in the output folder.
- **Annotated PNG images:** Showing the rosette center, inner removal circle, and detected leaf tips.
- **Excel file:** Containing quantitative measurements for downstream statistical analysis.
  
### Extracted Traits

- **RosetteCenter_(x,y):** Coordinates of the rosette center [row,column].
- **ProjectedRosetteArea_px:** Projected area of the rosette in pixels.
- **RosettePerimeter_px:** Perimeter of the rosette in pixels.
- **Circularity:** Measure of rosette shape circularity.
- **Compactness:** Measure of rosette compactness.
- **Skewness:** Measure of rosette shape asymmetry.
- **InnerExclusionPercentage_%:** Percentage of the rosette area excluded by the inner removal circle.
- **NumberInitialLeaves:** Number of initially detected leaves.
- **NumberDeletedLeaves:** Number of leaves manually deleted during correction.
- **NumberFinalLeaves:** Final number of leaves after manual correction.
- **ProjectedRosetteArea_cm2:** Projected area of the rosette in cm^2.
- **RosettePerimeter_cm:** Perimeter of the rosette in cm^2.
- **Resolution:** Resolution of the image.  
                         


## 5. Leaf Traits

The Leaf GUI enables automated segmentation and phenotyping of individual leaves.

Users can select image folders, visualize the generated binary masks, inspect the detected petiole, and extract leaf morphological features.

### Workflow

#### 1. Image Loading

Select the folder containing the leaf images, then choose an output folder to save the generated results. Click "Start" to begin the workflow.
<p align="center">
  <img src="Doc-Images/L1.png" width="55%">
</p>

#### 2. Petiole Position Identification

The GUI displays the original leaf image, its corresponding binary mask, and a processed image showing the detected leaf blade and petiole, separated by a line.
Select either Short Petiole or Long Petiole to determine the appropriate petiole separation position. Choose Short Petiole when the leaf visibly has a short petiole; otherwise, select Long Petiole.
The selected separation line will be displayed on the image for visual inspection. You can switch between the two options until you are satisfied with the result.
Optionally, enter the image resolution (pixels per cm) to obtain trait measurements in both pixels and centimeters. If the resolution field is left empty, measurements will be reported in pixels only.
Click "Confirm" once the selected petiole position is satisfactory.
<p align="center">
  <img src="Doc-Images/L2.png" width="55%">
</p>

#### 3. Leaf Trait Calculation

The GUI automatically calculates leaf morphological traits based on the binary mask and the confirmed petiole position.

#### 4. Export Results

The following outputs are automatically exported to the selected output folder:
- **Binary masks:** Saved separately in the output folder.
- **Excel file:** Containing quantitative leaf measurements for downstream statistical analysis.
  
### Extracted Traits

- **TotalLeafArea_px:** Total area of the segmented leaf, including the petiole, in pixels.
- **LeafBladeArea_px:** Area of the leaf blade, excluding the petiole, in pixels.
- **PetioleArea_px:** Area of the detected petiole in pixels.
- **LeafAspectRatio:** Aspect ratio of the leaf.
- **PetioleLength_px:** Length of the detected petiole in pixels.
- **TotalLeafArea_cm2:** Total area of the segmented leaf, including the petiole, in cm^2.
- **LeafBladeArea_cm2:**  Area of the leaf blade, excluding the petiole, in  cm^2.
- **PetioleArea_cm2:** Area of the detected petiole in cm^2.
- **PetioleLength_cm:** Length of the detected petiole in cm.
- **Resolution:** Resolution of the image.                       

<p align="center">
  <img src="Doc-Images/Rosette_GUI_1.png" width="45%">
  <img src="Doc-Images/Rosette_GUI_2.png" width="45%">
  <img src="Doc-Images/Rosette_GUI_3.png" width="45%">
  <img src="Doc-Images/Rosette_GUI_4.png" width="45%">
</p>


---

**Author:** Adeleh Dehghani Nazhvani

**Language:** Python

**Application:** Automated plant phenotyping

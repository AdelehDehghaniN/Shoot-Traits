# Shoot-Traits
# Automated Plant Phenotyping GUIs 🌱

A collection of Python-based graphical user interfaces (GUIs) for automated plant phenotyping in *Arabidopsis thaliana*. These tools facilitate the extraction of rosette- and leaf-level morphological traits from plant images using image processing and segmentation techniques.

The repository contains two independent applications:

- **Rosette GUI:** Automated extraction of rosette-level morphological traits.
- **Leaf GUI:** Automated extraction of leaf-level morphological traits.

## 1. Contents

```text
Shoot-Phenotyping/
│
├── Code/
│   ├── Leaf_GUI.py
│   ├── Roseete_GUI.py
├── /
│
├── Demo/
│   ├── Bur-0_rosette.jpg
│   └── Bur-0_leaf.jpg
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

Tkinter is used to create the graphical user interfaces and is included in most standard Python installations.

See `requirements.txt` for the complete list of dependencies.

## 3. Installation

**Step 1. Clone the repository**

```bash
git clone https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git
```

**Step 2. Navigate to the project directory**

```bash
cd YOUR_REPOSITORY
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
pip install -r requirements.txt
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

The Rosette GUI is designed for automated phenotyping of *Arabidopsis thaliana* rosettes from plant images.

Users can select image folders, visualize the generated binary masks, inspect detected leaves, make manual corrections, and extract rosette morphological features.

### Workflow

1. Image loading and preprocessing.
2. Automated rosette segmentation and binary mask generation.
3. Leaf detection.
4. Calculation of rosette morphological traits.
5. Export of binary masks, annotated rosette images, and quantitative measurements.

### Extracted Traits

- **RosetteCenter_(x,y):** Coordinates of the rosette center.
- **ProjectedRosetteArea_px:** Projected area of the rosette.
- **RosettePerimeter_px:** Perimeter of the rosette.
- **Circularity:** Measure of rosette shape circularity.
- **Compactness:** Measure of rosette compactness.
- **Skewness:** Measure of rosette shape asymmetry.
- **InnerExclusionPercentage_%:** Percentage of the rosette area excluded by the inner removal circle.
- **NumberInitialLeaves:** Number of initially detected leaves.
- **NumberDeletedLeaves:** Number of leaves manually deleted during correction.
- **NumberFinalLeaves:** Final number of leaves after manual correction.

### Leaf Detection Options

Users can manually click on the rosette image to define the rosette center. The GUI also provides options to adjust the radius of the inner removal circle as a percentage of the rosette size.

Detected leaves can be visually inspected and manually corrected. Users can add missing leaves or delete incorrectly detected leaves before confirming the final results.

### Output

- **Binary masks:** Saved separately in the output folder.
- **Annotated PNG images:** Showing the rosette center, inner removal circle, and detected leaf tips.
- **Excel file:** Containing quantitative measurements for downstream statistical analysis.

## 5. Leaf Traits

The Leaf GUI enables automated segmentation and phenotyping of individual leaves.

Users can select image folders, visualize the generated binary masks, inspect the detected petiole, and extract leaf morphological features.

### Workflow

1. Image loading and preprocessing.
2. Automated leaf segmentation and binary mask generation.
3. Petiole detection and extraction.
4. Calculation of leaf morphological traits.
5. Export of binary masks and quantitative measurements.

### Extracted Traits

- **TotalLeafArea_px:** Total area of the segmented leaf, including the petiole.
- **LeafBladeArea_px:** Area of the leaf blade, excluding the petiole.
- **PetioleArea_px:** Area of the detected petiole.
- **LeafAspectRatio:** Aspect ratio of the leaf.
- **PetioleLength_px:** Length of the detected petiole.

### Petiole Detection Options

The GUI provides two alternative options for petiole detection, corresponding to **short** and **long** petiole estimates.

Users can switch between the two detection results, visually inspect the detected petiole, and select the preferred result before confirming the measurements.

### Output

- Binary masks are saved separately in the output folder.
- Quantitative leaf measurements are exported to an Excel file for downstream analysis.

## 6. Demo

### Rosette GUI

A demonstration of the Rosette GUI, including image processing, segmentation, and trait extraction.

![Rosette GUI Demo](Demo/Rosette_GUI.gif)

### Leaf GUI

A demonstration of the Leaf GUI, showing leaf segmentation, petiole detection, and trait extraction.

![Leaf GUI Demo](Demo/Leaf_GUI.gif)

---

**Author:** Adeleh Dehghani Nazhvani

**Language:** Python

**Application:** Automated plant phenotyping of *Arabidopsis thaliana*
│
├── Leaf_GUI/
│   ├── ...
│
├── Demo/
│   ├── Rosette_GUI.gif
│   └── Leaf_GUI.gif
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

Tkinter is used to create the graphical user interfaces and is included in most standard Python installations.

See `requirements.txt` for the complete list of dependencies.

## 3. Installation

**Step 1. Clone the repository**

```bash
git clone https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git
```

**Step 2. Navigate to the project directory**

```bash
cd YOUR_REPOSITORY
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
pip install -r requirements.txt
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

The Rosette GUI is designed for automated phenotyping of Arabidopsis rosettes from plant images.

It processes plant images, generates binary masks, and extracts morphological features describing rosette architecture and shape.

The extracted traits include:

- **Rosette area:** Total area occupied by the rosette.
- **Perimeter:** Length of the rosette boundary.
- **Circularity:** Measure of how closely the rosette shape resembles a circle.
- **Compactness:** Measure describing the spatial compactness of the rosette.
- **Skewness:** Measure describing the asymmetry of the rosette shape.
- **Leaf number:** Number of leaves detected in the rosette.

The results are exported for further statistical analysis.

## 5. Leaf Traits

The Leaf GUI enables automated segmentation and phenotyping of individual leaves.

Users can select image folders, generate binary masks, inspect segmentation results, and extract leaf morphological features.

The workflow includes:

1. Image loading and preprocessing.
2. Automated leaf segmentation and binary mask generation.
3. Petiole detection and extraction.
4. Calculation of leaf morphological traits.
5. Export of segmentation masks and measurements.

The extracted traits include:

- **Leaf area:** Total area of the segmented leaf.
- **Petiole length:** Length of the detected petiole.
- **Leaf number:** Number of leaves identified in the rosette.

The GUI also provides options for inspecting and correcting segmentation results before confirming the measurements.

The resulting binary masks are saved separately, and quantitative measurements are exported to an Excel file for downstream analysis.

## 6. Demo

### Rosette GUI

A demonstration of the Rosette GUI, including image processing, segmentation, and trait extraction.

![Rosette GUI Demo](Demo/Rosette_GUI.jpg)

### Leaf GUI

A demonstration of the Leaf GUI, showing leaf segmentation, petiole detection, and trait extraction.

![Leaf GUI Demo](Demo/Leaf_GUI.jpg)

---

**Author:** Adeleh Dehghani Nazhvani

**Language:** Python

**Application:** Automated plant phenotyping of *Arabidopsis thaliana*

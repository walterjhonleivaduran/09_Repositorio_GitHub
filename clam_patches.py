"""Run CLAM segmentation and its foreground patch extraction on the calibrated ROI."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from runtime_paths import configure_python, external_path, runtime_dir


def patches(clam, image):
    sys.path.insert(0, str(clam))
    from wsi_core.WholeSlideImage import WholeSlideImage

    slide = WholeSlideImage(str(image))
    try:
        # Keep CLAM segmentation and reduce minimum contour sizes for a cropped ROI.
        slide.segmentTissue(
            seg_level=0, sthresh=8, mthresh=7, close=4, use_otsu=False,
            filter_params={"a_t": 4, "a_h": 1, "max_n_holes": 8},
        )
        output = image.with_suffix(".h5")
        with TemporaryDirectory(prefix=".clam-", dir=image.parent) as temp:
            slide.process_contours(
                temp, patch_level=0, patch_size=256, step_size=256,
                use_padding=True, contour_fn="four_pt",
            )
            generated = Path(temp) / output.name
            if not generated.is_file():
                raise RuntimeError("CLAM did not produce foreground patches")
            generated.replace(output)
        return output
    finally:
        slide.wsi.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--clam", type=Path, help="Local CLAM checkout, outside Google Drive")
    p.add_argument("--image", required=True, type=Path)
    args = p.parse_args()
    project = Path(__file__).resolve().parent.parent
    configure_python(project)
    clam = external_path(args.clam or runtime_dir(project) / "CLAM", project)
    print(patches(clam, args.image.resolve()))



@echo off
rem Run this from D:\2027\paper3_repo. Copies your already-run scripts, slide lists and result tables into place.
set S=D:\2027\scripts
set L=D:\2027\downloaded plan_slides
copy "%S%\analyze_slides.py" scripts\ 
copy "%S%\download_ct_patient_slides.py" scripts\
copy "%S%\download_extension.py" scripts\
copy "%S%\download_slides_parallel.py" scripts\
copy "%S%\external_census.py" scripts\
copy "%S%\extract_features.py" scripts\
copy "%S%\multimodal.py" scripts\
copy "%L%\selected_slides.csv" selected_slides\
copy "%L%\selected_slides_extended.csv" selected_slides\
copy "%L%\selected_slides_ct56.csv" selected_slides\
copy "%S%\slide_plan.csv" selected_slides\
copy "%S%\slide_results.csv" results\
copy "%S%\multimodal_results.csv" results\
copy "%S%\external_census.csv" results\
echo.
echo Still needed by hand: survival_results.csv (put in results) - find it with: dir D:\2027\survival_results.csv /s

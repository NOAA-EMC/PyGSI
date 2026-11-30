#!/bin/sh -e
# run_error_model_estimate.sh

#--------------- User modified options below -----------------
config_path=./config_files/ 
errinfo_path=./fix/errinfo.txt
sensor=atms_n20
Channels="1 2 3 4 5 6 7 16 17 18 19 20 21 22" # ATMS
surf_type_num=2 # 0: all, 1: ocean, 2: land, 3: snow, 4: ice

out_csv_dir=./output/csv/$sensor
out_png_dir=./output/plots/$sensor
mkdir -p $out_csv_dir
mkdir -p $out_png_dir/histograms $out_png_dir/errmodels $out_png_dir/2dhist

machine=${machine:-orion}
if [ $machine = orion ]; then
   PyGSI=${PyGSI:-/Path/TO/PyGSI/}
elif [ $machine = hera ]; then
   PyGSI=${PyGSI:-/Path/TO/PyGSI/}
else
   echo "Machine $machine not found"
   exit 1
fi
#-------------- Do not modify below this line ----------------

case $surf_type_num in
    0) surf_str="all" ;;
    1) surf_str="ocean" ;;
    2) surf_str="land" ;;
    3) surf_str="snow" ;;
    4) surf_str="ice" ;;
    *) surf_str="all" ;;
esac

module use $PyGSI/modulefiles
module load PyGSI/$machine

python scripts/plot_2dhist.py -d $config_path -s $sensor -e $errinfo_path --out_png $out_png_dir/2dhist --surf $surf_str --channels $Channels

python scripts/estimate_err_model.py -d $config_path -s $sensor -e $errinfo_path --out_csv $out_csv_dir --out_png $out_png_dir/errmodels --surf $surf_str -c $Channels

txt_file=${out_csv_dir}/estimated_parameters_${surf_str}.txt
python scripts/plot_norm_hist.py -d $config_path -s $sensor -t $txt_file --out_png $out_png_dir/histograms --surf $surf_str --channels $Channels

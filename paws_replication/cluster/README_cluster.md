# Running PAWS on the cluster

Only do this once the local benchmarks match BEBOP V and EBLM XIV.

1. **Copy the project up** from your PC. Replace `<user>` and the hostname with the ones Tufts gives you.
   ```
   ssh <user>@login-prod.pax.tufts.edu "mkdir -p ~/eblm"
   scp paws_upload.zip combined_s1d_harps.zip combined_s1d_eblm07.zip combined_s1d_eblm14.zip <user>@login-prod.pax.tufts.edu:~/eblm/
   ```
   `paws_upload.zip` holds only the code, masks and target lists. Don't upload the local `runs/` folder.
   Then on the cluster:
   ```
   cd ~/eblm
   unzip -q paws_upload.zip
   unzip -q combined_s1d_harps.zip -d combined_s1d_harps
   unzip -q combined_s1d_eblm07.zip -d combined_s1d_eblm07
   unzip -q combined_s1d_eblm14.zip -d combined_s1d_eblm14
   ```
   Check that the folders end up as `combined_s1d_harps/combined_s1d_harps/*.fits`, the same layout as on your PC.
2. **One-time setup** (about 20 min): `module load gcc`, then `bash paws_replication/cluster/setup_cluster.sh`.
3. **Make the target list:** `python paws_replication/cluster/make_targets.py > paws_replication/cluster/targets_all.txt`. This lists all 447 spectra.
4. **Submit:**
   ```
   mkdir -p paws_replication/cluster/logs
   N=$(wc -l < paws_replication/cluster/targets_all.txt)
   sbatch --array=1-$N%100 paws_replication/cluster/paws_array.sbatch
   ```
   Check progress with `squeue -u $USER`.
5. **Copy the results back:** `scp -r <user>@login-prod.pax.tufts.edu:~/eblm/paws_replication/runs .`. Then run `python compare_benchmarks.py runs/harps runs/coralie07 runs/coralie14`.

To test with only a few stars, put them in a separate list and run `sbatch --export=ALL,TARGETS=$PWD/mylist.txt --array=1-5 ...`.

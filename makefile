PROGR_DIR_PATH = $(CURDIR)/code

all:
	make install_open-mpi;
install_open-mpi:
	make libs;
	killall python; killall mpi_mlfma; rm -rf tmp*;
	./run.sh;
	killall python; killall mpi_mlfma; rm -rf tmp*;
package:
	make clean;
	python $(PROGR_DIR_PATH)/makePackage.py;
libs:
	cd $(PROGR_DIR_PATH)/MoM && $(MAKE) libs communicateZnearBlocks mpi_mlfma mesh_functions_seb mesh_cubes distribute_Z_cubes RWGs_renumbering compute_Z_near compute_SAI_precond
communicateZnearBlocks mpi_mlfma distribute_Z_cubes RWGs_renumbering compute_Z_near compute_SAI_precond mesh_functions_seb mesh_cubes:
	cd $(PROGR_DIR_PATH)/MoM && $(MAKE) $@
check:
	python3 tests/run_tests.py
documentation:
	make -C doc documentation;
clean:
	rm -rf *~ *.pyc *.out *.tar *.gz *.tgz MPIcommand.sh GMSHcommand.sh __pycache__;
	cd run_in_out; rm -rf *~ *.pyc __pycache__;
	make -C $(PROGR_DIR_PATH) clean;
	make -C geo clean;
	make -C installScripts clean;
	make -C doc clean;
	rm -rf Puma-EM;
	rm -rf tmp*;
	rm -rf result* simuDir*;
docker_run:
	if [ "${shell docker images -q pumaem 2> /dev/null}" = "" ]; then \
		docker build . -t pumaem; \
	fi
	docker run --rm -u $(shell id -u ${USER} ):$(shell id -g ${USER} ) \
       -v $(shell pwd):/opt/share -w /opt/share pumaem /bin/bash -c \
       "make CFLAGS=\"-c -O3 -fPIC -pthread -march=native -mfpmath=both\""
documentation_from_docker:
	make -C doc documentation_from_docker;

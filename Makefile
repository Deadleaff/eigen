prog: main.o algorithm.o read_make_matrix.o
	gcc main.o algorithm.o  read_make_matrix.o -o prog -lm
main.o: main.c header.h
	gcc main.c -c -Wall -Wextra -Werror
algorithm.o: algorithm.c
	gcc algorithm.c -c -Wall -Wextra -Werror
read_make_matrix.o: read_make_matrix.c
	gcc read_make_matrix.c -c -Wall -Wextra -Werror
clean:
	rm -f main.o algorithm.o output.o read_make_matrix.o prog 
prog_debug: main_debug.o algorithm_debug.o read_make_matrix_debug.o
	gcc main.o algorithm.o  read_make_matrix.o -o prog_debug -lm -g
main_debug.o: main.c header.h
	gcc main.c -c -Wall -Wextra -Werror -g
algorithm_debug.o: algorithm.c
	gcc algorithm.c -c -Wall -Wextra -Werror -g
read_make_matrix_debug.o: read_make_matrix.c
	gcc read_make_matrix.c -c -Wall -Wextra -Werror -g
clean_debug:
	rm -f prog_debug

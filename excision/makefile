compiler=gcc
flags= -march=native -Inauty -O4

all: excise

excise: excise.c
	$(compiler) -o excise excise.c cageGen.c nauty/nauty.a  $(flags)

clean:
	rm -f excise
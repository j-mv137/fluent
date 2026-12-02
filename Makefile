CC     ?= gcc
CFLAGS ?= -Wall -Wextra -O2

SRC := $(wildcard *.c)
HDR := $(wildcard *.h)
OBJ := $(SRC:.c=.o)
LIB := libfluent.a

all: $(LIB)

$(LIB): $(OBJ)
	$(AR) rcs $@ $^

%.o: %.c $(HDR)
	$(CC) $(CFLAGS) -c $< -o $@

clean:
ifeq ($(SHELL),sh.exe)
	del /q $(OBJ) $(LIB) 2>nul
else
	rm -f $(OBJ) $(LIB)
endif

.PHONY: all clean

targets := preprocess $(patsubst %.cpp,%.o,$(wildcard *.cpp))

.PHONY: $(targets) clean
$(targets):
	$(MAKE) -C .. voxel/$@

clean:
	$(RM) preprocess *.o *.d

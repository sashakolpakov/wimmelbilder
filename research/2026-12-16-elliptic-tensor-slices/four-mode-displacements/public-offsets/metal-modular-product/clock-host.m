// One Metal command buffer at a time for sequential bits of the elliptic clock.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double wall(void) {
    return clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW) * 1e-9;
}

static void fail(NSString *reason) {
    fprintf(stderr, "clock-host: %s\n", reason.UTF8String);
    exit(EXIT_FAILURE);
}

static uint32_t le32(const uint8_t *bytes) {
    uint32_t value;
    memcpy(&value, bytes, sizeof(value));
    return CFSwapInt32LittleToHost(value);
}

int main(int argc, const char **argv) {
    @autoreleasepool {
        if (argc != 4) fail(@"usage: clock-host CLOCK_SOURCE_FILE INPUT_FILE OUTPUT_FILE");
        double start = wall();
        double cpuStart = clock_gettime_nsec_np(CLOCK_PROCESS_CPUTIME_ID) * 1e-9;
        NSError *error = nil;
        NSString *sourcePath = [NSString stringWithUTF8String:argv[1]];
        NSString *inputPath = [NSString stringWithUTF8String:argv[2]];
        NSString *outputPath = [NSString stringWithUTF8String:argv[3]];
        NSString *source = [NSString stringWithContentsOfFile:sourcePath
            encoding:NSUTF8StringEncoding error:&error];
        if (!source) fail(error.localizedDescription);
        NSData *input = [NSData dataWithContentsOfFile:inputPath options:NSDataReadingMappedIfSafe error:&error];
        if (!input) fail(error.localizedDescription);
        const uint64_t configBytes = 117 * sizeof(uint16_t);
        const uint64_t headerBytes = 2 * sizeof(uint32_t) + configBytes;
        if (input.length < headerBytes) fail(@"truncated header");
        const uint8_t *data = input.bytes;
        uint32_t lanes = le32(data), bits = le32(data + sizeof(uint32_t));
        if (!lanes) fail(@"lane count must be positive");
        uint64_t instructionBytes = (uint64_t)bits * sizeof(uint32_t);
        uint64_t stateBytes = (uint64_t)lanes * 9 * 58 * sizeof(uint16_t);
        if (input.length != headerBytes + instructionBytes + stateBytes)
            fail(@"input size does not match the lane and bit counts");
        const uint8_t *instructions = data + headerBytes;
        for (uint32_t i = 0; i < bits; i++)
            if (le32(instructions + (uint64_t)i * sizeof(uint32_t)) > 3)
                fail(@"clock instruction has bits outside the two-bit encoding");

        uint32_t chunk = 4;
        const char *override = getenv("METAL_CLOCK_CHUNK_BITS");
        if (override) {
            if (strlen(override) != 1 || override[0] < '1' || override[0] > '4')
                fail(@"METAL_CLOCK_CHUNK_BITS must be 1, 2, 3 or 4");
            chunk = (uint32_t)(override[0]-'0');
        }

        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        if (!device) fail(@"no default Metal device");
        if (MAX(instructionBytes, stateBytes) > device.maxBufferLength)
            fail(@"clock data exceeds the Metal device buffer limit");
        double before = wall();
        id<MTLLibrary> library = [device newLibraryWithSource:source options:nil error:&error];
        if (!library) fail(error.localizedDescription);
        double libraryTime = wall() - before;
        before = wall();
        id<MTLFunction> function = [library newFunctionWithName:@"step"];
        if (!function) fail(@"compiled library is missing kernel step");
        id<MTLComputePipelineState> pipeline = [device newComputePipelineStateWithFunction:function error:&error];
        if (!pipeline) fail(error.localizedDescription);
        double pipelineTime = wall() - before;
        before = wall();
        id<MTLCommandQueue> queue = [device newCommandQueue];
        MTLResourceOptions storage = MTLResourceStorageModeShared;
        id<MTLBuffer> state = [device newBufferWithBytes:instructions+instructionBytes length:stateBytes options:storage];
        id<MTLBuffer> config = [device newBufferWithBytes:data+8 length:configBytes options:storage];
        id<MTLBuffer> ops = bits ? [device newBufferWithBytes:instructions length:instructionBytes options:storage]
                                : [device newBufferWithLength:sizeof(uint32_t) options:storage];
        if (!queue || !state || !config || !ops) fail(@"could not allocate command queue or shared buffers");
        double uploadTime = wall() - before;
        NSUInteger width = MIN(lanes, MIN(pipeline.threadExecutionWidth, pipeline.maxTotalThreadsPerThreadgroup));
        double gpuTime = 0, maxCommand = 0;
        uint64_t commands = 0;
        before = wall();
        for (uint32_t lo = 0; lo < bits; ) {
            @autoreleasepool {
                uint32_t range[2] = {lo, lo + MIN(bits-lo, chunk)};
                id<MTLCommandBuffer> buffer = [queue commandBuffer];
                id<MTLComputeCommandEncoder> encoder = [buffer computeCommandEncoder];
                if (!buffer || !encoder) fail(@"could not create Metal command");
                [encoder setComputePipelineState:pipeline];
                [encoder setBuffer:state offset:0 atIndex:0];
                [encoder setBuffer:config offset:0 atIndex:1];
                [encoder setBuffer:ops offset:0 atIndex:2];
                [encoder setBytes:range length:sizeof(range) atIndex:3];
                [encoder dispatchThreads:MTLSizeMake(lanes,1,1) threadsPerThreadgroup:MTLSizeMake(width,1,1)];
                [encoder endEncoding];
                [buffer commit];
                [buffer waitUntilCompleted];
                if (buffer.status != MTLCommandBufferStatusCompleted || buffer.error)
                    fail([NSString stringWithFormat:@"Metal command [%u,%u) failed: %@",
                          range[0],range[1],buffer.error.localizedDescription ?: @"command did not complete"]);
                double duration = buffer.GPUEndTime - buffer.GPUStartTime;
                gpuTime += duration;
                maxCommand = MAX(maxCommand, duration);
                commands++;
                lo = range[1];
            }
        }
        double dispatchTime = wall() - before;
        before = wall();
        NSData *answer = [NSData dataWithBytes:state.contents length:stateBytes];
        if (![answer writeToFile:outputPath options:NSDataWritingAtomic error:&error])
            fail(error.localizedDescription);
        double outputTime = wall() - before;
        NSDictionary *report = @{
            @"device":device.name, @"lanes":@(lanes), @"suffix_bits":@(bits), @"chunk_bits":@(chunk),
            @"commands":@(commands), @"threads_per_threadgroup":@(width), @"output_bytes":@(stateBytes),
            @"msl_library_s":@(libraryTime), @"pipeline_create_s":@(pipelineTime),
            @"shared_buffer_setup_s":@(uploadTime), @"dispatch_wait_wall_s":@(dispatchTime),
            @"summed_gpu_command_s":@(gpuTime), @"max_gpu_command_s":@(maxCommand),
            @"readback_write_s":@(outputTime), @"total_s":@(wall()-start),
            @"process_cpu_s":@(clock_gettime_nsec_np(CLOCK_PROCESS_CPUTIME_ID)*1e-9-cpuStart)
        };
        NSData *json = [NSJSONSerialization dataWithJSONObject:report options:NSJSONWritingSortedKeys error:&error];
        if (!json) fail(error.localizedDescription);
        fwrite(json.bytes, 1, json.length, stdout);
        putchar('\n');
    }
    return 0;
}

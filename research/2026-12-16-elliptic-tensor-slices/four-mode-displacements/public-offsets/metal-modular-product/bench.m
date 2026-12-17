#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <flint/fmpz.h>
#include <time.h>
#include <stdlib.h>

static double now(void){return clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW)*1e-9;}
static double active(void){return clock_gettime_nsec_np(CLOCK_PROCESS_CPUTIME_ID)*1e-9;}
static void stop(NSString *s){fprintf(stderr,"%s\n",s.UTF8String);exit(1);}
static NSData *readfile(NSString *s){NSData *v=[NSData dataWithContentsOfFile:s];if(!v)stop(s);return v;}
static void cpu(const ulong *left,const ulong *right,ulong *out,NSUInteger count,const fmpz_t n){
    fmpz_t a,b,z;
    fmpz_init(a);fmpz_init(b);fmpz_init(z);
    for(NSUInteger i=0;i<count;i++){
        fmpz_set_ui_array(a,left+15*i,15);fmpz_set_ui_array(b,right+15*i,15);
        fmpz_mul(z,a,b);fmpz_mod(z,z,n);
        fmpz_get_ui_array(out+15*i,15,z);
    }
    fmpz_clear(z);fmpz_clear(b);fmpz_clear(a);
}

int main(void){@autoreleasepool{
    id<MTLDevice> device=MTLCreateSystemDefaultDevice();
    if(!device)stop(@"no Metal device");
    NSError *err=nil;
    NSString *source=[NSString stringWithContentsOfFile:@"mul.metal" encoding:NSUTF8StringEncoding error:&err];
    if(!source)stop(err.localizedDescription);
    double t=now();
    id<MTLLibrary> lib=[device newLibraryWithSource:source options:nil error:&err];
    if(!lib)stop(err.localizedDescription);
    double compiled=now()-t;t=now();
    id<MTLComputePipelineState> pipe=[device newComputePipelineStateWithFunction:[lib newFunctionWithName:@"modular_product"] error:&err];
    if(!pipe)stop(err.localizedDescription);
    double piped=now()-t;
    id<MTLCommandQueue> queue=[device newCommandQueue];
    NSData *as=readfile(@"a.bin"), *bs=readfile(@"b.bin"),*cfg=readfile(@"cfg.bin"),*expected=readfile(@"expected.bin");
    if(cfg.length!=234 || as.length!=120*32768 || as.length!=bs.length || as.length!=expected.length)stop(@"invalid input sizes");
    ulong modulus[15]={0};
    memcpy(modulus,cfg.bytes,116);
    fmpz_t n; fmpz_init(n); fmpz_set_ui_array(n,modulus,15);
    NSMutableArray *reports=[NSMutableArray array];
    for(NSNumber *requested in @[@128,@4096,@32768]){
        NSUInteger count=requested.unsignedIntegerValue, bytes=120*count;
        NSMutableData *cpuout=[NSMutableData dataWithLength:bytes], *gpuout=[NSMutableData dataWithLength:bytes];
        for(int repeat=0;repeat<9;repeat++){@autoreleasepool{
            double cpus=0, cpu_active=0, gpu=0, gpu_core=0, upload=0, download=0;
            for(int part=0;part<2;part++){
                if((part+repeat)%2==0){
                    t=now(); double a=active(); cpu(as.bytes,bs.bytes,cpuout.mutableBytes,count,n);
                    cpu_active=active()-a; cpus=now()-t;
                    if(memcmp(cpuout.bytes,expected.bytes,bytes)) stop(@"CPU disagrees with integer reference");
                }else{
                    t=now();
                    id<MTLBuffer> a=[device newBufferWithBytes:as.bytes length:bytes options:MTLResourceStorageModeShared];
                    id<MTLBuffer> b=[device newBufferWithBytes:bs.bytes length:bytes options:MTLResourceStorageModeShared];
                    id<MTLBuffer> config=[device newBufferWithBytes:cfg.bytes length:cfg.length options:MTLResourceStorageModeShared];
                    id<MTLBuffer> out=[device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
                    if(!a||!b||!config||!out) stop(@"Metal allocation failed");
                    upload=now()-t;
                    id<MTLCommandBuffer> cb=[queue commandBuffer];
                    id<MTLComputeCommandEncoder> enc=[cb computeCommandEncoder];
                    [enc setComputePipelineState:pipe];
                    [enc setBuffer:a offset:0 atIndex:0]; [enc setBuffer:b offset:0 atIndex:1];
                    [enc setBuffer:config offset:0 atIndex:2]; [enc setBuffer:out offset:0 atIndex:3];
                    [enc dispatchThreads:MTLSizeMake(count,1,1) threadsPerThreadgroup:MTLSizeMake(pipe.threadExecutionWidth,1,1)];
                    [enc endEncoding];[cb commit];[cb waitUntilCompleted];
                    if(cb.status!=MTLCommandBufferStatusCompleted) stop(cb.error.localizedDescription);
                    double copytime=now();
                    memcpy(gpuout.mutableBytes,out.contents,bytes);
                    download=now()-copytime; gpu=now()-t;gpu_core=cb.GPUEndTime-cb.GPUStartTime;
                    if(memcmp(gpuout.bytes,expected.bytes,bytes)) stop(@"Metal output disagrees with integer reference");
                }
            }
            [reports addObject:@{@"count":requested,@"repeat":@(repeat),@"cpu_flint_s":@(cpus),@"cpu_active_s":@(cpu_active),
              @"gpu_complete_s":@(gpu),@"gpu_command_s":@(gpu_core),
              @"gpu_allocate_and_write_s":@(upload),@"gpu_readback_s":@(download)}];
        }}
    }
    fmpz_clear(n);
    NSDictionary *report=@{@"metal_device":device.name,@"unified_memory":@(device.hasUnifiedMemory),
      @"thread_execution_width":@(pipe.threadExecutionWidth),@"runtime_msl_compile_s":@(compiled),
      @"pipeline_create_s":@(piped),@"rows":reports};
    NSData *json=[NSJSONSerialization dataWithJSONObject:report options:NSJSONWritingPrettyPrinted error:&err];
    if(!json)stop(err.localizedDescription);
    fwrite(json.bytes,1,json.length,stdout);puts("");
}return 0;}
